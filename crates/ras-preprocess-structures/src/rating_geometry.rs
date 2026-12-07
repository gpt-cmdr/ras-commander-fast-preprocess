//! Rebuilds the cross-section profiles used at each face of an internal 2D bridge.

use anyhow::{Context, Result, ensure};
use hdf5_reader::Hdf5File;
use serde_json::{Value, json};

use crate::input::{STRUCTURES, records, rows, text};
use ras_commander_fast_preprocess_hdf::attrs::AttrValue;

type Point = [f64; 2];
type Profile = Vec<Point>;
type Record = std::collections::BTreeMap<String, AttrValue>;

struct FaceProfiles {
    floor: Profile,
    soffit: Profile,
    piered_floor: Profile,
}

fn indexed_profile<'a>(data: &'a [[f32; 2]], record: &Record, key: &str) -> Result<&'a [[f32; 2]]> {
    let get = |suffix| -> Result<usize> {
        let field = format!("{key} ({suffix})");
        let value = record
            .get(&field)
            .and_then(AttrValue::as_i64)
            .with_context(|| format!("missing profile field {field}"))?;
        Ok(usize::try_from(value)?)
    };
    let index = get("Index")?;
    let count = get("Count")?;
    data.get(index..)
        .and_then(|p| p.get(..count))
        .with_context(|| format!("{key} profile is out of range"))
}

fn line_elevation([a, b]: [Point; 2], station: f64) -> f64 {
    a[1] + (station - a[0]) / (b[0] - a[0]) * (b[1] - a[1])
}

fn elevation(profile: &[Point], station: f64, right: bool) -> Result<f64> {
    let index = profile.partition_point(|p| p[0] < station || (right && p[0] == station));
    if index > 0 && profile[index - 1][0] == station {
        return Ok(profile[index - 1][1]);
    }
    let next = profile.get(index).context("station beyond profile")?;
    let prev = profile.get(index.wrapping_sub(1));
    if next[0] == station {
        return Ok(next[1]);
    }
    Ok(line_elevation(
        [*prev.context("station before profile")?, *next],
        station,
    ))
}

fn push_unique(profile: &mut Profile, point: Point) {
    if profile.last() != Some(&point) {
        profile.push(point);
    }
}

/// The deck and ground bound one or more passages. Add crossings at the
/// points where their order changes and close the soffit to the ground at
/// vertical abutments. The two profiles retain the ends of dry gaps.
fn clip(ground: &[Point], lid: &[Point]) -> Result<(Profile, Profile)> {
    let mut openings = Vec::<Profile>::new();
    let mut opening = Profile::new();
    for segment in lid.windows(2) {
        let [a, b] = [segment[0], segment[1]];
        if a[0] == b[0] {
            if !opening.is_empty() {
                openings.push(std::mem::take(&mut opening));
            }
            continue;
        }
        let start = a[0].max(ground[0][0]);
        let end = b[0].min(ground[ground.len() - 1][0]);
        if start >= end {
            continue;
        }
        let first = ground.partition_point(|p| p[0] <= start);
        let last = ground.partition_point(|p| p[0] < end);
        let mut points = Profile::with_capacity(last.saturating_sub(first) + 2);
        points.push([start, elevation(ground, start, true)?]);
        points.extend_from_slice(&ground[first..last]);
        points.push([end, elevation(ground, end, false)?]);
        for pair in points.windows(2) {
            let [left, right] = [pair[0], pair[1]];
            let below_left = left[1] - line_elevation([a, b], left[0]);
            let below_right = right[1] - line_elevation([a, b], right[0]);
            if below_left <= 0.0 {
                push_unique(&mut opening, left);
            }
            if below_left * below_right < 0.0 {
                let station =
                    left[0] + (right[0] - left[0]) * below_left / (below_left - below_right);
                push_unique(&mut opening, [station, line_elevation([a, b], station)]);
            }
            if below_right <= 0.0 {
                push_unique(&mut opening, right);
            } else if !opening.is_empty() {
                openings.push(std::mem::take(&mut opening));
            }
        }
    }
    if !opening.is_empty() {
        openings.push(opening);
    }
    let mut floor = Profile::new();
    let mut soffit = Profile::new();
    for passage in openings {
        let (left, right) = (passage[0], passage[passage.len() - 1]);
        if left[0] >= right[0] {
            continue;
        }
        floor.extend(passage);
        push_unique(&mut soffit, left);
        push_unique(&mut soffit, [left[0], elevation(lid, left[0], true)?]);
        for &point in lid.iter().filter(|p| left[0] < p[0] && p[0] < right[0]) {
            push_unique(&mut soffit, point);
        }
        push_unique(&mut soffit, [right[0], elevation(lid, right[0], false)?]);
        push_unique(&mut soffit, right);
    }
    ensure!(
        floor.len() >= 2 && soffit.len() >= 2,
        "bridge opening has no ground below its soffit"
    );
    Ok((floor, soffit))
}

fn intersect(mut edge: [Point; 2], profile: &[Point], right: bool) -> Result<Point> {
    let [[a, za], [b, zb]] = edge;
    if a == b {
        let z = elevation(profile, a, right)?;
        ensure!(za <= z && z <= zb, "pier edge does not span profile");
        return Ok([a, z]);
    }
    if a > b {
        edge.swap(0, 1);
    }
    let mut intersection = None;
    for pair in profile.windows(2) {
        let left = pair[0][0].max(edge[0][0]);
        let right = pair[1][0].min(edge[1][0]);
        if left >= right {
            continue;
        }
        let chord = [pair[0], pair[1]];
        let d_left = line_elevation(chord, left) - line_elevation(edge, left);
        let d_right = line_elevation(chord, right) - line_elevation(edge, right);
        if d_left * d_right <= 0.0 && d_left != d_right {
            let x = left + (right - left) * d_left / (d_left - d_right);
            let point = [x, line_elevation(chord, x)];
            ensure!(
                intersection.is_none_or(|before| before == point),
                "pier edge crosses profile more than once"
            );
            intersection = Some(point);
        }
    }
    intersection.context("pier edge does not intersect profile")
}

fn pier_points(
    floor: &[Point],
    soffit: &[Point],
    center: f64,
    [base, top]: [Point; 2],
) -> Result<[Point; 4]> {
    ensure!(
        center.is_finite() && base[0] > 0.0 && top[0] > 0.0 && base[1] < top[1],
        "invalid two-point pier profile"
    );
    let side = |sign: f64| [base, top].map(|[width, z]| [center + sign * width * 0.5, z]);
    let left = side(-1.0);
    let right = side(1.0);
    Ok([
        intersect(left, floor, true)?,
        intersect(left, soffit, true)?,
        intersect(right, soffit, false)?,
        intersect(right, floor, false)?,
    ])
}

fn valid_profile(profile: &[Point], vertical_edges: bool) -> bool {
    profile.len() >= 2
        && profile.iter().flatten().all(|v| v.is_finite())
        && profile[0][0] < profile[profile.len() - 1][0]
        && profile
            .windows(2)
            .all(|w| w[0][0] < w[1][0] || (vertical_edges && w[0][0] == w[1][0]))
}

fn face_profiles(
    records: &[&Record],
    pier_data: &[[f32; 2]],
    ground: &[[f32; 2]],
    lid: &[[f32; 2]],
    side: &str,
) -> Result<FaceProfiles> {
    let pair = |p: [f32; 2]| p.map(f64::from);
    let ground = ground.iter().copied().map(pair).collect::<Profile>();
    let lid = lid.iter().copied().map(pair).collect::<Profile>();
    ensure!(
        valid_profile(&ground, false) && valid_profile(&lid, true),
        "bridge face needs finite ground and soffit profiles in ascending station order"
    );
    let (floor, soffit) = clip(&ground, &lid)?;
    // Soffit elevations and stations are stored as binary32 before piercing.
    let pier_soffit = soffit
        .iter()
        .map(|p| p.map(|v| f64::from(v as f32)))
        .collect::<Profile>();
    let mut piers = Vec::new();
    for record in records {
        ensure!(
            record.get("Use Debris").and_then(AttrValue::as_i64) == Some(0),
            "pier debris is unsupported"
        );
        let shape = indexed_profile(pier_data, record, &format!("{side} Profile"))?;
        let [base, top] = shape else {
            anyhow::bail!("pier needs a two-point width profile");
        };
        let center = record
            .get(&format!("{side} Station"))
            .and_then(AttrValue::as_f64)
            .context("missing pier station")?;
        piers.push(pier_points(
            &floor,
            &pier_soffit,
            center,
            [pair(*base), pair(*top)],
        )?);
    }
    piers.sort_by(|a, b| a[0][0].total_cmp(&b[0][0]));
    let mut piered_floor = Profile::with_capacity(floor.len() + 4 * piers.len());
    let mut index = 0;
    let mut end = f64::NEG_INFINITY;
    for pier in piers {
        let [a, u, v, b] = pier;
        ensure!(
            end < a[0] && a[0] < b[0] && u[0] < v[0],
            "overlapping or inverted pier"
        );
        let left = floor.partition_point(|p| p[0] < a[0]);
        piered_floor.extend_from_slice(&floor[index..left]);
        for point in pier {
            push_unique(&mut piered_floor, point);
        }
        index = floor.partition_point(|p| p[0] <= b[0]);
        end = b[0];
    }
    piered_floor.extend_from_slice(&floor[index..]);
    Ok(FaceProfiles {
        floor,
        soffit,
        piered_floor,
    })
}

/// The overflow section follows the higher of the face ground and the deck.
fn roadway_crest(ground: &[[f32; 2]], deck: &[[f32; 2]], lid: &[[f32; 2]]) -> Result<Profile> {
    let convert = |profile: &[[f32; 2]]| {
        profile
            .iter()
            .map(|p| p.map(f64::from))
            .collect::<Profile>()
    };
    let (ground, deck, lid) = (convert(ground), convert(deck), convert(lid));
    ensure!(
        valid_profile(&ground, false) && valid_profile(&deck, false) && valid_profile(&lid, true),
        "roadway crest needs finite ground, deck and soffit profiles in ascending station order"
    );
    let left = ground[0][0];
    let right = ground[ground.len() - 1][0];
    let deck_at = |x: f64| -> Result<f64> {
        let x = x.clamp(deck[0][0], deck[deck.len() - 1][0]);
        elevation(&deck, x, false)
    };
    let stations = |groups: &[&[Point]]| {
        let mut result = groups
            .iter()
            .flat_map(|profile| profile.iter().map(|p| p[0]))
            .filter(|&x| left <= x && x <= right)
            .collect::<Vec<_>>();
        result.sort_by(f64::total_cmp);
        result.dedup();
        result
    };
    let mut crest = Profile::new();
    for &[x, z] in &ground {
        let top = deck_at(x)?;
        if x == left || x == right || z >= top {
            crest.push([x, z.max(top)]);
        }
    }
    for x in stations(&[&deck, &lid])
        .into_iter()
        .filter(|&x| left < x && x < right)
    {
        let top = deck_at(x)?;
        if top >= elevation(&ground, x, false)? {
            crest.push([x, top]);
        }
    }
    for pair in stations(&[&ground, &deck]).windows(2) {
        let [a, b] = [pair[0], pair[1]];
        let low = elevation(&ground, a, false)? - deck_at(a)?;
        let high = elevation(&ground, b, false)? - deck_at(b)?;
        if low * high < 0.0 {
            let x = a + (b - a) * low / (low - high);
            crest.push([x, deck_at(x)?]);
        }
    }
    crest.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    crest.dedup();
    Ok(crest)
}

/// Native run-file profiles use eight-character single-precision fields.
fn run_file_value(value: f64) -> f32 {
    let single = value as f32;
    let x = f64::from(single);
    let digits = format!("{:.0}", x.abs().trunc()).len() + usize::from(x < 0.0);
    let places = 8usize.saturating_sub(digits + 1);
    let mut field = format!("{x:.places$}");
    if field.len() > 8 && places > 0 {
        let places = places - 1;
        field = format!("{x:.places$}");
    }
    field.parse().unwrap_or(single)
}

fn as_run_file(profile: Profile) -> Vec<[f32; 2]> {
    profile.into_iter().map(|p| p.map(run_file_value)).collect()
}

/// Generate the clipped floor, soffit, pier-adjusted floor, and roadway crest for each face
/// from the authored HDF. Reports unsupported faces without emitting any
/// rating curve.
pub fn report(file: &Hdf5File) -> Result<Value> {
    let structures = records(file, &format!("{STRUCTURES}/Attributes"))?;
    let internal_bridge = |row: &Record| {
        let area = text(row, "US SA/2D");
        text(row, "Type") == "Connection"
            && text(row, "Mode") == "Bridge Opening"
            && text(row, "US Type") == "2D"
            && text(row, "DS Type") == "2D"
            && !area.is_empty()
            && area == text(row, "DS SA/2D")
    };
    if !structures.iter().any(internal_bridge) {
        return Ok(json!([]));
    }
    let tables = records(file, &format!("{STRUCTURES}/Table Info"))?;
    ensure!(
        structures.len() == tables.len(),
        "structure table info length mismatch"
    );
    let data = rows::<f32, 2>(file, &format!("{STRUCTURES}/Profile Data"))?;
    let pier_path = format!("{STRUCTURES}/Pier Attributes");
    let (piers, pier_data) = if file.dataset(&pier_path).is_ok() {
        (
            records(file, &pier_path)?,
            rows(file, &format!("{STRUCTURES}/Pier Data"))?,
        )
    } else {
        (Vec::new(), Vec::new())
    };
    let mut report = Vec::new();
    for (id, (row, info)) in structures.iter().zip(&tables).enumerate() {
        if !internal_bridge(row) {
            continue;
        }
        let local_piers = piers
            .iter()
            .filter(|r| r.get("Structure ID").and_then(AttrValue::as_i64) == i64::try_from(id).ok())
            .collect::<Vec<_>>();
        let faces = ["US", "DS"]
            .into_iter()
            .map(|side| {
                let ground = || indexed_profile(&data, info, &format!("{side} BR Profile"));
                let lid = || indexed_profile(&data, info, &format!("{side} BR Lid Profile"));
                let result = (|| {
                    ensure!(
                        ["Weir Skew", "Pier Skew"].into_iter().all(|field| {
                            row.get(field).and_then(AttrValue::as_f32) == Some(0.0)
                        }),
                        "skewed 2D bridge geometry is unqualified"
                    );
                    face_profiles(&local_piers, &pier_data, ground()?, lid()?, side)
                })();
                match result {
                    Ok(face) => {
                        let mut report = json!({
                            "side": side,
                            "floor": as_run_file(face.floor),
                            "soffit": as_run_file(face.soffit),
                            "piered_floor": as_run_file(face.piered_floor),
                        });
                        let crest = (|| {
                            let deck =
                                indexed_profile(&data, info, &format!("{side} BR Weir Profile"))?;
                            roadway_crest(ground()?, deck, lid()?)
                        })();
                        match crest {
                            Ok(crest) => report["roadway_crest"] = json!(as_run_file(crest)),
                            Err(error) => {
                                report["roadway_crest_refused"] = json!(format!("{error:#}"))
                            }
                        }
                        report
                    }
                    Err(error) => json!({"side": side, "refused": format!("{error:#}")}),
                }
            })
            .collect::<Vec<_>>();
        report.push(json!({"structure": id, "name": text(row, "Connection"), "faces": faces}));
    }
    Ok(json!(report))
}
