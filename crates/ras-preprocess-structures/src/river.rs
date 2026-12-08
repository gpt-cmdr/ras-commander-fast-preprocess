//! River-side stations for lateral structures.

use std::collections::BTreeMap;

use anyhow::{Context, Result, bail, ensure};
use hdf5_reader::Hdf5File;
use ras_commander_fast_preprocess_hdf::AttrValue;

use crate::input::{Input, Point, Record, STRUCTURES, Structure, polylines, records, text};
use crate::weir::{along_nearest, polyline_length};
use crate::x87::{self, Ext};

type Station = (String, f32);

pub(crate) struct Headwater {
    pub stations: Vec<Station>,
    pub implicit_tailwater: Option<Result<[Point; 2]>>,
}

fn headwater_stations(
    sections: impl IntoIterator<Item = (String, Option<f32>)>,
    distance: f32,
    weir_end: f32,
) -> Result<Vec<Station>> {
    ensure!(
        distance.is_finite() && distance >= 0.0,
        "headwater distance must be finite and non-negative"
    );
    ensure!(
        weir_end.is_finite() && weir_end > 0.0,
        "the weir profile must have a positive downstream station"
    );
    let mut station = 0.0 - distance;
    let mut rows = Vec::new();
    for (id, reach_length) in sections {
        ensure!(
            !id.is_empty() && id.is_ascii() && id.len() <= 10,
            "river station {id:?} does not fit the fixed-width weir table"
        );
        rows.push((id, station));
        if station >= weir_end {
            return Ok(rows);
        }
        let next = station + reach_length.context("missing overbank reach length")?;
        ensure!(
            next.is_finite() && next > station,
            "overbank reach length must advance the weir station"
        );
        station = next;
    }
    bail!("the headwater reach ends before the downstream end of the weir")
}

fn spatial_stations(
    sections: impl IntoIterator<Item = (String, Option<f32>, Option<Point>)>,
    line: &[Point],
    weir_end: f32,
) -> Result<Vec<Station>> {
    ensure!(
        line.len() >= 2 && line.iter().flatten().all(|z| z.is_finite()),
        "lateral centerline needs at least two finite points"
    );
    let length = polyline_length(line);
    ensure!(
        length.is_finite() && length > 0.0 && weir_end.is_finite() && weir_end > 0.0,
        "centerline and profile lengths must be positive and finite"
    );
    let scale = Ext::from(weir_end) / Ext::new(length);
    let mut selected = Vec::new();
    for (id, length_to_next, point) in sections {
        ensure!(
            !id.is_empty() && id.is_ascii() && id.len() <= 10,
            "river station {id:?} does not fit the fixed-width weir table"
        );
        let point = point.context("missing cross-section cut line at the overbank")?;
        ensure!(
            point.iter().all(|z| z.is_finite()),
            "non-finite cut-line point"
        );
        let along = along_nearest(line, point);
        selected.push((id, length_to_next, point, along));
        if selected.len() > 1 && along == length {
            break;
        }
    }
    ensure!(
        selected.len() >= 2 && selected.last().is_some_and(|s| s.3 == length),
        "the headwater reach does not bracket the drawn lateral centerline"
    );
    let offset = |a: Point, b: Point, point: Point, reach_length: Option<f32>| -> Result<Ext> {
        let reach_length = reach_length.context("missing overbank reach length")?;
        ensure!(
            a != b && reach_length.is_finite() && reach_length > 0.0,
            "end stations need distinct cut-line points and a positive reach length"
        );
        let fraction = x87::projection(a, b, point).clamp(0.0, 1.0);
        Ok(Ext::new(fraction) * Ext::from(reach_length))
    };
    let n = selected.len();
    let start = offset(selected[0].2, selected[1].2, line[0], selected[0].1)?;
    let end = offset(
        selected[n - 1].2,
        selected[n - 2].2,
        line[line.len() - 1],
        selected[n - 2].1,
    )?;
    let mut rows = Vec::with_capacity(n);
    for (idx, (id, _, _, along)) in selected.into_iter().enumerate() {
        let z = match idx {
            0 => Ext::new(0.0) - start * scale,
            i if i == n - 1 => Ext::from(weir_end) + end * scale,
            _ => Ext::from(along as f32) * scale,
        };
        rows.push((id, x87::vb_round(z.f32(), 2)));
    }
    ensure!(
        rows.windows(2).all(|w| w[1].1 > w[0].1),
        "river-side weir stationing is not increasing"
    );
    Ok(rows)
}

fn from_attributes(
    attrs: &Record,
    cross_sections: &[Record],
    profile: &[[f32; 2]],
    spatial: Option<(&[Point], &[Vec<Vec<Point>>])>,
) -> Result<Vec<Station>> {
    let river = text(attrs, "US River");
    let reach = text(attrs, "US Reach");
    let start = text(attrs, "US RS");
    ensure!(
        !river.is_empty() && !reach.is_empty() && !start.is_empty(),
        "the lateral structure must identify its upstream cross section"
    );
    let channel = spatial.is_none()
        && text(attrs, "DS Type") == "--"
        && attrs.get("LW HW Position").and_then(AttrValue::as_i64) == Some(2);
    let left = !channel && left_bank(attrs)?;
    let length_key = if channel {
        "Len Channel"
    } else if left {
        "Len Left"
    } else {
        "Len Right"
    };
    let first = profile.first().context("missing weir profile")?[0];
    let end = profile.last().context("missing weir profile")?[0];
    ensure!(first == 0.0, "the weir profile must start at station zero");
    let mut sections = cross_sections
        .iter()
        .enumerate()
        .filter(|(_, row)| text(row, "River") == river && text(row, "Reach") == reach)
        .map(|(index, row)| {
            (
                index,
                text(row, "RS"),
                row.get(length_key).and_then(AttrValue::as_f32),
            )
        })
        .peekable();
    while sections.peek().is_some_and(|(_, id, _)| id != &start) {
        sections.next();
    }
    ensure!(
        sections.peek().is_some(),
        "the headwater cross section {river}, {reach}, {start} is absent"
    );
    if let Some((line, cut_lines)) = spatial {
        let points = sections.map(|(index, id, length)| {
            let point = bank_end(&cut_lines[index], left);
            (id, length, point)
        });
        spatial_stations(points, line, end)
    } else {
        let distance = attrs
            .get("LW HW Distance")
            .and_then(AttrValue::as_f32)
            .context("missing headwater distance")?;
        headwater_stations(sections.map(|(_, id, length)| (id, length)), distance, end)
    }
}

fn left_bank(attrs: &Record) -> Result<bool> {
    match attrs.get("LW HW Position").and_then(AttrValue::as_i64) {
        Some(0) => Ok(true),
        Some(3) => Ok(false),
        _ => bail!("headwater position is outside the left and right overbanks"),
    }
}

fn bank_end(cut_line: &[Vec<Point>], left: bool) -> Option<Point> {
    match cut_line {
        [part] if left => part.first().copied(),
        [part] => part.last().copied(),
        _ => None,
    }
}

fn bank_point(points: &[(f32, Point)], station: f32) -> Result<Point> {
    let pair = points
        .windows(2)
        .find(|pair| pair[0].0 <= station && station <= pair[1].0)
        .context("the headwater cross sections do not bracket the crest endpoint")?;
    let (a, start) = pair[0];
    let (b, end) = pair[1];
    let fraction = (f64::from(station) - f64::from(a)) / (f64::from(b) - f64::from(a));
    Ok(std::array::from_fn(|i| {
        start[i] + fraction * (end[i] - start[i])
    }))
}

/// An undrawn crest uses the headwater station chart to locate its endpoints along the bank.
/// An active user chart affects the mesh end even though the default HW chart is still generated.
fn implicit_crest(
    attrs: &Record,
    cross_sections: &[Record],
    cut_lines: &[Vec<Vec<Point>>],
    stations: &[Station],
    profile_end: f32,
) -> Result<[Point; 2]> {
    let river = text(attrs, "US River");
    let reach = text(attrs, "US Reach");
    let left = left_bank(attrs)?;
    let mut points = Vec::with_capacity(stations.len());
    for (id, z) in stations {
        let (i, _) = cross_sections
            .iter()
            .enumerate()
            .find(|(_, row)| {
                text(row, "River") == river && text(row, "Reach") == reach && text(row, "RS") == *id
            })
            .with_context(|| {
                format!("weir chart cross section {river}, {reach}, {id} is absent")
            })?;
        let point = bank_end(&cut_lines[i], left).context("missing bank cut-line endpoint")?;
        ensure!(
            z.is_finite() && point.iter().all(|v| v.is_finite()),
            "the weir chart has non-finite station or coordinates"
        );
        points.push((*z, point));
    }
    ensure!(
        points.windows(2).all(|pair| pair[0].0 < pair[1].0),
        "the authored headwater chart must increase"
    );
    Ok([bank_point(&points, 0.0)?, bank_point(&points, profile_end)?])
}

fn overrides(file: &Hdf5File) -> Result<BTreeMap<usize, Vec<Station>>> {
    let mut by_id = BTreeMap::new();
    for row in records(
        file,
        &format!("{STRUCTURES}/User Defined Weir Connectivity"),
    )? {
        if text(&row, "HW/TW") != "HW" {
            continue;
        }
        let id = row
            .get("SID")
            .and_then(AttrValue::as_i64)
            .and_then(|id| usize::try_from(id).ok())
            .context("missing structure identifier in the headwater override")?;
        let station = row
            .get("Station")
            .and_then(AttrValue::as_f32)
            .context("missing headwater override station")?;
        by_id
            .entry(id)
            .or_insert_with(Vec::new)
            .push((text(&row, "RS/FP"), station));
    }
    Ok(by_id)
}

fn needs_implicit_crest(s: &Structure) -> bool {
    s.ds.is_2d() && s.centerline.iter().all(Vec::is_empty)
}

/// Rebuild the default river side and locate any undrawn weir's mesh endpoints from authored inputs.
pub(crate) fn read(file: &Hdf5File, input: &Input) -> Result<BTreeMap<usize, Result<Headwater>>> {
    let eligible = input
        .structures
        .iter()
        .filter(|s| s.kind == "Lateral" && s.us.kind == "XS");
    if eligible.clone().next().is_none() {
        return Ok(BTreeMap::new());
    }
    let attributes = records(file, &format!("{STRUCTURES}/Attributes"))?;
    ensure!(
        attributes.len() == input.structures.len(),
        "structure attributes changed during the read"
    );
    let cross_sections = records(file, "Geometry/Cross Sections/Attributes")?;
    let cut_lines = if eligible
        .clone()
        .any(|s| needs_implicit_crest(s) || s.line().is_some_and(|p| !p.is_empty()))
    {
        let lines = polylines(file, "Geometry/Cross Sections/Polyline")?;
        ensure!(
            lines.len() == cross_sections.len(),
            "cross-section cut lines and attributes differ in length"
        );
        lines
    } else {
        Vec::new()
    };
    let user_stations = eligible
        .clone()
        .any(|s| needs_implicit_crest(s) && s.use_override_hw)
        .then(|| overrides(file))
        .transpose()?
        .unwrap_or_default();
    Ok(eligible
        .map(|s| {
            let stationing = (|| {
                let spatial = if s.centerline.iter().all(Vec::is_empty) {
                    None
                } else {
                    Some((
                        s.line()
                            .context("the drawn lateral centerline is multipart")?,
                        cut_lines.as_slice(),
                    ))
                };
                let attrs = &attributes[s.id];
                let profile = s.profile(input, "Centerline Profile");
                let stations = from_attributes(attrs, &cross_sections, profile, spatial)?;
                let implicit_tailwater = needs_implicit_crest(s).then(|| {
                    let chart = if s.use_override_hw {
                        user_stations
                            .get(&s.id)
                            .context("missing active headwater override")?
                    } else {
                        &stations
                    };
                    let profile_end = profile.last().context("missing weir profile")?[0];
                    implicit_crest(attrs, &cross_sections, &cut_lines, chart, profile_end)
                });
                Ok(Headwater {
                    stations,
                    implicit_tailwater,
                })
            })();
            (s.id, stationing)
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sections() -> impl Iterator<Item = (String, Option<f32>)> {
        [("300", Some(12.0)), ("200*", Some(20.0)), ("100", None)]
            .into_iter()
            .map(|(id, length)| (id.to_owned(), length))
    }

    #[test]
    fn headwater_includes_the_first_section_beyond_the_crest() -> Result<()> {
        let rows = headwater_stations(sections(), 2.0, 25.0)?;
        assert_eq!(
            rows,
            [
                ("300".to_owned(), -2.0),
                ("200*".to_owned(), 10.0),
                ("100".to_owned(), 30.0),
            ]
        );
        let rows = headwater_stations(sections(), 0.0, 10.0)?;
        assert_eq!(rows[0].1.to_bits(), 0.0f32.to_bits());
        assert_eq!(rows.len(), 2);
        Ok(())
    }

    #[test]
    fn headwater_stops_on_an_uncovered_or_degenerate_reach() {
        assert!(headwater_stations(sections(), 2.0, 31.0).is_err());
        assert!(headwater_stations(sections(), f32::NAN, 25.0).is_err());
        let sections = [("300".to_owned(), Some(0.0)), ("200".to_owned(), None)];
        assert!(headwater_stations(sections, 0.0, 1.0).is_err());
    }

    #[test]
    fn undrawn_crest_uses_the_overbank_station_chart() -> Result<()> {
        let points = [
            (-50.0, [150.0, 200.0]),
            (50.0, [200.0, 250.0]),
            (200.0, [300.0, 350.0]),
        ];
        assert_eq!(bank_point(&points, 0.0)?, [175.0, 225.0]);
        assert_eq!(bank_point(&points, 125.0)?, [250.0, 300.0]);
        assert!(bank_point(&points, 201.0).is_err());
        Ok(())
    }

    #[test]
    fn drawn_headwater_uses_profile_scale_and_overbank_reach_lengths() -> Result<()> {
        let sections = [
            ("300".to_owned(), Some(15.0), Some([0.0, 0.0])),
            ("200".to_owned(), Some(25.0), Some([10.0, 0.0])),
            ("100".to_owned(), None, Some([20.0, 0.0])),
        ];
        let rows = spatial_stations(sections, &[[2.0, 1.0], [18.0, 1.0]], 20.0)?;
        assert_eq!(
            rows,
            [
                ("300".to_owned(), -3.75),
                ("200".to_owned(), 10.0),
                ("100".to_owned(), 26.25),
            ]
        );
        Ok(())
    }
}
