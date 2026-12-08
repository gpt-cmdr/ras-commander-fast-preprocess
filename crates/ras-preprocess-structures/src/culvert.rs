//! Culvert barrel centerlines and 2D endpoint cells.

use anyhow::{Context, Result, ensure};
use hdf5_reader::Hdf5File;
use ras_commander_fast_preprocess_hdf::attrs::AttrValue;

use std::collections::BTreeMap;

use serde_json::{Value, json};

use crate::input::{
    Input, Mesh, Point, Record, STRUCTURES, indexed_slice, polylines, records, rows, text,
};
use crate::output::{Dataset, Products, compare_dataset};
use crate::walk::{bounding_box, cell_polygon, polygon_contains, segment_length};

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

pub const BARREL_GROUP: &str = "Geometry/Structures/Culvert Groups/Barrels";

struct CellPolygon {
    bounds: [f64; 4],
    ring: Vec<Point>,
}

fn prepare_cells(mesh: &Mesh) -> Result<Vec<CellPolygon>> {
    (0..mesh.real_cells)
        .map(|index| {
            let [start, count] = mesh.cell_faces_info[index];
            let faces =
                indexed_slice(&mesh.cell_faces, start, count).context("invalid cell face range")?;
            ensure!(faces.len() >= 3, "cell has fewer than three faces");
            for &[face, _] in faces {
                let face = usize::try_from(face)?;
                let endpoints = mesh
                    .face_facepoints
                    .get(face)
                    .context("invalid cell face index")?;
                let [start, count] = mesh.face_perimeter_info[face];
                ensure!(
                    endpoints
                        .iter()
                        .all(|&i| (i as usize) < mesh.facepoints.len())
                        && mesh.face_cells[face].iter().any(|&i| i as usize == index)
                        && indexed_slice(&mesh.face_perimeter, start, count).is_some(),
                    "invalid face endpoints, adjacency, or perimeter"
                );
            }
            let ring = cell_polygon(mesh, index);
            ensure!(
                ring.iter().flatten().all(|x| x.is_finite()),
                "non-finite cell perimeter"
            );
            Ok(CellPolygon {
                bounds: bounding_box(&ring),
                ring,
            })
        })
        .collect()
}

fn on_edge(a: Point, b: Point, p: Point) -> bool {
    if !(0..2).all(|i| a[i].min(b[i]) <= p[i] && p[i] <= a[i].max(b[i])) {
        return false;
    }
    let lhs = (b[0] - a[0]) * (p[1] - a[1]);
    let rhs = (b[1] - a[1]) * (p[0] - a[0]);
    // Refuse also when rounding in the orientation calculation can hide an edge hit.
    (lhs - rhs).abs() <= 4.0 * f64::EPSILON * (lhs.abs() + rhs.abs())
}

fn endpoint_cell(cells: &[CellPolygon], point: Point) -> Result<usize> {
    let mut found = None;
    for (index, cell) in cells.iter().enumerate() {
        let [x, y] = point;
        let [min_x, min_y, max_x, max_y] = cell.bounds;
        if x < min_x || x > max_x || y < min_y || y > max_y {
            continue;
        }
        ensure!(
            !cell
                .ring
                .windows(2)
                .any(|edge| on_edge(edge[0], edge[1], point)),
            "barrel endpoint lies on a cell boundary"
        );
        if polygon_contains(&cell.ring, cell.bounds, point) {
            ensure!(found.is_none(), "barrel endpoint lies in overlapping cells");
            found = Some(index);
        }
    }
    found.context("barrel endpoint lies outside the real cells")
}

fn packed_barrel_cells(bytes: Vec<u8>) -> Dataset {
    Dataset {
        shape: vec![bytes.len() / 24],
        dtype: json!([
            ["Structure ID", "<i4"],
            ["Culv Group ID", "<i4"],
            ["Barrel ID", "<i4"],
            ["Cell Index", "<i4"],
            ["Station Start", "<f4"],
            ["Station End", "<f4"],
        ]),
        bytes,
    }
}

/// The two qualified products are a complete replacement for this nested group.
pub const BARREL_CELL_NAMES: [&str; 2] = ["Upstream Cells", "Downstream Cells"];

/// Regenerate cells for explicit, single-barrel groups on ungated 2D-to-2D connections.
pub fn explicit_barrel_cells(file: &Hdf5File) -> Result<Products> {
    let input = Input::read(file)?.context("geometry has no structures")?;
    let attributes = records(file, &format!("{STRUCTURES}/Attributes"))?;
    let mut declared = BTreeMap::new();
    for (structure, attr) in input.structures.iter().zip(&attributes) {
        if structure.kind == "Connection" {
            let count = integer(attr, "Culvert Groups")
                .and_then(|n| usize::try_from(n).ok())
                .context("invalid connection culvert-group count")?;
            if count > 0 {
                ensure!(
                    structure.us.is_2d() && structure.ds.is_2d(),
                    "structure {} has a non-2D culvert endpoint (including SA/2D)",
                    structure.id
                );
                declared.insert(structure.id, count);
            }
        }
    }
    ensure!(
        !declared.is_empty(),
        "geometry has no 2D/2D culvert connections"
    );

    let tables = records(file, &format!("{STRUCTURES}/Table Info"))?;
    for &id in declared.keys() {
        let structure = &input.structures[id];
        let attr = &attributes[id];
        let table = tables
            .get(id)
            .context("missing connection table information")?;
        ensure!(
            integer(table, "RC (Count)") == Some(0) && integer(attr, "Use RC Family") == Some(0),
            "structure {id} has an unqualified rating-curve layout"
        );
        ensure!(
            structure.mode == "Weir/Gate/Culverts"
                && integer(attr, "Gate Groups") == Some(0)
                && integer(attr, "Use Override HW Connectivity") == Some(0)
                && integer(attr, "Use Override TW Connectivity") == Some(0),
            "structure {id} has an unqualified culvert connection layout"
        );
    }

    let groups = records(file, &format!("{STRUCTURES}/Culvert Groups/Attributes"))?;
    let mut group_owners = BTreeMap::new();
    for (id, group) in groups.iter().enumerate() {
        let owner = integer(group, "Structure ID")
            .and_then(|v| usize::try_from(v).ok())
            .filter(|&v| v < input.structures.len())
            .context("invalid culvert group structure index")?;
        if input.structures[owner].kind == "Connection" {
            let count = declared
                .get_mut(&owner)
                .context("extra culvert group on connection")?;
            *count = count
                .checked_sub(1)
                .context("extra culvert group on connection")?;
            ensure!(
                integer(group, "Barrels") == Some(1),
                "group {id} is not single-barrel"
            );
            group_owners.insert(id, owner);
        }
    }
    ensure!(
        declared.values().all(|&count| count == 0),
        "missing connection culvert groups"
    );

    let barrels = records(file, &format!("{BARREL_GROUP}/Attributes"))?;
    let lines = polylines(file, &format!("{BARREL_GROUP}/Centerline"))?;
    ensure!(
        lines.len() == barrels.len(),
        "barrel centerline and attribute counts differ"
    );
    let mut prepared = BTreeMap::new();
    let mut products = [Vec::new(), Vec::new()];
    for (barrel_id, barrel) in barrels.iter().enumerate() {
        let structure_id = integer(barrel, "Structure ID")
            .and_then(|v| usize::try_from(v).ok())
            .context("invalid barrel structure index")?;
        let structure = input
            .structures
            .get(structure_id)
            .context("barrel structure index is out of bounds")?;
        let group_id = integer(barrel, "Culvert Group ID")
            .and_then(|v| usize::try_from(v).ok())
            .context("invalid barrel group index")?;
        let group = groups
            .get(group_id)
            .context("barrel group index is out of bounds")?;
        ensure!(
            integer(group, "Structure ID") == integer(barrel, "Structure ID"),
            "barrel {barrel_id} points to a different structure's culvert group"
        );
        if structure.kind != "Connection" {
            continue;
        }
        ensure!(
            group_owners.remove(&group_id) == Some(structure_id),
            "group {group_id} has an undeclared or additional barrel"
        );
        ensure!(
            integer(barrel, "Default Centerline") == Some(0),
            "barrel {barrel_id} requires a generated centerline"
        );
        ensure!(
            matches!(integer(group, "Shape"), Some(1 | 4))
                && integer(group, "Use Momentum") == Some(0),
            "barrel {barrel_id} is outside the tested opening and momentum layout"
        );
        let span = group
            .get("Span")
            .and_then(AttrValue::as_f32)
            .filter(|v| v.is_finite() && *v > 0.0)
            .context("culvert span must be finite and positive")?;
        let [line] = lines[barrel_id].as_slice() else {
            anyhow::bail!("barrel {barrel_id} needs one explicit centerline part");
        };
        let [upstream, downstream] = line.as_slice() else {
            anyhow::bail!("barrel {barrel_id} needs a two-point centerline");
        };
        ensure!(
            upstream != downstream && line.iter().flatten().all(|x| x.is_finite()),
            "barrel {barrel_id} has an invalid centerline"
        );

        for ((side, point), destination) in [(&structure.us, upstream), (&structure.ds, downstream)]
            .into_iter()
            .zip(&mut products)
        {
            let mesh = input
                .mesh(&side.area)
                .context("culvert endpoint mesh is missing")?;
            let cells = match prepared.entry(mesh.id) {
                std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(prepare_cells(mesh)?)
                }
            };
            let cell = endpoint_cell(cells, *point)
                .with_context(|| format!("barrel {barrel_id} in flow area {:?}", side.area))?;
            for index in [structure.id, group_id, barrel_id, cell] {
                destination.extend_from_slice(&i32::try_from(index)?.to_le_bytes());
            }
            destination.extend_from_slice(&0.0_f32.to_le_bytes());
            destination.extend_from_slice(&span.to_le_bytes());
        }
    }

    ensure!(group_owners.is_empty(), "missing culvert barrel attributes");
    Ok(BARREL_CELL_NAMES
        .into_iter()
        .zip(products.map(packed_barrel_cells))
        .collect())
}

/// Compare the generated endpoint tables with a completed geometry.
pub fn compare_explicit_barrel_cells(native: &Hdf5File, products: &Products) -> Result<Value> {
    let [up, down] = BARREL_CELL_NAMES;
    let compare = |name| -> Result<Value> {
        let path = format!("{BARREL_GROUP}/{name}");
        let product = &products[name];
        let mut report = compare_dataset(native, &path, product)?;
        if let Ok(dataset) = native.dataset(&path)
            && dataset.shape() != [product.shape[0] as u64]
        {
            report["bitwise"] = json!(false);
            report["shape_matches"] = json!(false);
        }
        Ok(report)
    };
    Ok(json!({"upstream": compare(up)?, "downstream": compare(down)?}))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn explicit_barrel_cell_requires_unique_polygon_containment() -> Result<()> {
        let cell = |x: f64| {
            let ring = vec![[x, 0.0], [x + 2.0, 0.0], [x + 2.0, 2.0], [x, 2.0], [x, 0.0]];
            CellPolygon {
                bounds: bounding_box(&ring),
                ring,
            }
        };
        let cells = [cell(0.0), cell(1.0)];
        assert_eq!(endpoint_cell(&cells, [0.5, 1.0])?, 0);
        assert_eq!(endpoint_cell(&cells, [2.5, 1.0])?, 1);
        assert!(endpoint_cell(&cells, [1.5, 1.0]).is_err());
        assert!(endpoint_cell(&cells, [3.5, 1.0]).is_err());
        for point in [[0.0, 1.0], [0.0, 0.0], [1.0, 1.0], [2.0, 1.0]] {
            assert!(
                endpoint_cell(&cells, point)
                    .unwrap_err()
                    .to_string()
                    .contains("boundary")
            );
        }
        Ok(())
    }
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
