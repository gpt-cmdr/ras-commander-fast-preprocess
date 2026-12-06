//! Default centerline of a simple culvert barrel on a storage-to-2D connection.

use anyhow::Result;
use hdf5_reader::Hdf5File;
use ras_commander_fast_preprocess_hdf::attrs::AttrValue;

use crate::input::{Point, Record, STRUCTURES, polylines, records, rows, text};
use crate::walk::segment_length;

fn default_barrel(
    line: &[Point],
    profile_end: f32,
    station: f32,
    length: f32,
) -> Option<[Point; 2]> {
    if !profile_end.is_finite()
        || !station.is_finite()
        || !length.is_finite()
        || station <= 0.0
        || station >= profile_end
        || length <= 0.0
    {
        return None;
    }

    let segments = line
        .windows(2)
        .map(|ends| (ends, segment_length(ends[0], ends[1])));
    let line_length: f64 = segments.clone().map(|(_, len)| len).sum();
    // The station is authored in profile coordinates and rescaled to the XY
    // centerline. Native rounds that rescaled station to a single before locating it.
    let scaled_station =
        f64::from((f64::from(station) * line_length / f64::from(profile_end)) as f32);
    let half_length = f64::from(length) * 0.5;
    let mut start = 0.0;
    for (ends, len) in segments {
        let end = start + len;
        if start < scaled_station && scaled_station < end {
            let [x, y] = ends[0];
            let dx = ends[1][0] - x;
            let dy = ends[1][1] - y;
            let fraction = (scaled_station - start) / len;
            let midpoint = [x + fraction * dx, y + fraction * dy];
            let offset = [-dy / len * half_length, dx / len * half_length];
            return Some([
                [midpoint[0] - offset[0], midpoint[1] - offset[1]],
                [midpoint[0] + offset[0], midpoint[1] + offset[1]],
            ]);
        }
        start = end;
    }
    None
}

fn integer(row: &Record, name: &str) -> Option<i64> {
    row.get(name).and_then(AttrValue::as_i64)
}

fn single_default_barrel(file: &Hdf5File) -> Result<Option<[Point; 2]>> {
    let base = format!("{STRUCTURES}/Culvert Groups");
    let groups_path = format!("{base}/Attributes");
    if file.dataset(&groups_path).is_err() {
        return Ok(None);
    }
    let attributes = records(file, &format!("{STRUCTURES}/Attributes"))?;
    let [structure] = attributes.as_slice() else {
        return Ok(None);
    };
    if text(structure, "Type") != "Connection"
        || text(structure, "Mode") != "Weir/Gate/Culverts"
        || text(structure, "US Type") != "SA"
        || text(structure, "DS Type") != "2D"
        || integer(structure, "Culvert Groups") != Some(1)
    {
        return Ok(None);
    }

    let groups = records(file, &groups_path)?;
    let barrels = records(file, &format!("{base}/Barrels/Attributes"))?;
    let ([group], [barrel]) = (groups.as_slice(), barrels.as_slice()) else {
        return Ok(None);
    };
    if integer(group, "Structure ID") != Some(0)
        || integer(group, "Shape") != Some(2)
        || integer(group, "Barrels") != Some(1)
        || integer(barrel, "Structure ID") != Some(0)
        || integer(barrel, "Culvert Group ID") != Some(0)
        || integer(barrel, "Default Centerline") != Some(1)
    {
        return Ok(None);
    }
    let (Some(length), Some(station)) = (
        group.get("Length").and_then(AttrValue::as_f32),
        barrel.get("US Station").and_then(AttrValue::as_f32),
    ) else {
        return Ok(None);
    };
    if barrel.get("DS Station").and_then(AttrValue::as_f32) != Some(station) {
        return Ok(None);
    }

    let tables = records(file, &format!("{STRUCTURES}/Table Info"))?;
    let [table] = tables.as_slice() else {
        return Ok(None);
    };
    let (Some(index), Some(count)) = (
        integer(table, "Centerline Profile (Index)").and_then(|n| usize::try_from(n).ok()),
        integer(table, "Centerline Profile (Count)").and_then(|n| usize::try_from(n).ok()),
    ) else {
        return Ok(None);
    };
    let profiles: Vec<[f32; 2]> = rows(file, &format!("{STRUCTURES}/Profile Data"))?;
    let Some(profile) = profiles.get(index..).and_then(|p| p.get(..count)) else {
        return Ok(None);
    };
    let (Some([0.0, _]), Some([profile_end, _])) = (profile.first(), profile.last()) else {
        return Ok(None);
    };
    let lines = polylines(file, &format!("{STRUCTURES}/Centerline"))?;
    let [feature] = lines.as_slice() else {
        return Ok(None);
    };
    let [line] = feature.as_slice() else {
        return Ok(None);
    };
    Ok(default_barrel(line, *profile_end, station, length))
}

/// Compare the regenerated default single-box barrel line with native 7.0.2
/// connectivity. Returns no comparison outside this bounded layout.
pub fn compare_default_barrel(authored: &Hdf5File, native: &Hdf5File) -> Result<Option<bool>> {
    let Some(expected) = single_default_barrel(authored)? else {
        return Ok(None);
    };
    let base = format!("{STRUCTURES}/Culvert Groups/Barrels/Centerline");
    let info = rows::<i32, 4>(native, &format!("{base} Info"))?;
    let parts = rows::<i32, 2>(native, &format!("{base} Parts"))?;
    let points = rows::<f64, 2>(native, &format!("{base} Points"))?;
    Ok(Some(
        info == [[0, 2, 0, 1]]
            && parts == [[0, 2]]
            && points.len() == 2
            && points
                .iter()
                .flatten()
                .zip(expected.iter().flatten())
                .all(|(native, regenerated)| native.to_bits() == regenerated.to_bits()),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn station_is_scaled_to_the_polyline_and_the_barrel_follows_its_local_normal() {
        let line = [[0.0, 0.0], [6.0, 0.0], [6.0, 14.0]];
        assert_eq!(
            default_barrel(&line, 40.0, 20.0, 6.0),
            Some([[9.0, 4.0], [3.0, 4.0]]),
        );
        assert_eq!(default_barrel(&line, 40.0, 12.0, 6.0), None);
        assert_eq!(default_barrel(&line, 40.0, 0.0, 6.0), None);

        let fractional = [[0.0, 0.0], [4.0, 0.0], [4.0, 9.0]];
        let y = f64::from(5.2_f32) - 4.0;
        assert_eq!(
            default_barrel(&fractional, 10.0, 4.0, 4.0),
            Some([[6.0, y], [2.0, y]]),
        );
    }
}
