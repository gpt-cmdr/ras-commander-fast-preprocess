//! Map pipe nodes into the authored surface perimeters and compiled 2D cell faces.

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::reader::{Area2D, AreaParts, GeometryHdf};
use ras_commander_fast_preprocess_stage4::stage1::FacePolylines;

use crate::input::{Input, rows};
use crate::shape::Point;

#[derive(Clone, Copy, Debug)]
pub struct Surface {
    pub layer: &'static str,
    pub index: i32,
    pub cell: i32,
}

pub fn locate(geom: &GeometryHdf, pipes: &Input) -> Result<Vec<Option<Surface>>> {
    let mut locations = vec![None; pipes.nodes.len()];
    let file = geom.file();
    for (group, layer) in [
        ("2D Flow Areas", "2D Flow Area"),
        ("Storage Areas", "Storage Area"),
        ("XS Interpolation Surface", "XS IS"),
    ] {
        let path = format!("Geometry/{group}");
        if file.dataset(&format!("{path}/Polygon Info")).is_err() {
            continue;
        }
        let records = rows::<i32, 4>(file, &format!("{path}/Polygon Info"))?;
        let parts = rows::<i32, 2>(file, &format!("{path}/Polygon Parts"))?;
        let points = rows::<f64, 2>(file, &format!("{path}/Polygon Points"))?;
        let areas = if layer == "2D Flow Area" {
            geom.flow_area_records()?
        } else {
            Vec::new()
        };
        for (index, &[start, _, part_start, count]) in records.iter().enumerate().rev() {
            let rings = range(&parts, part_start, count)?
                .iter()
                .map(|&[offset, count]| range(&points, start + offset, count))
                .collect::<Result<Vec<_>>>()?;
            let selected = pipes
                .nodes
                .iter()
                .enumerate()
                .filter_map(|(id, node)| {
                    (locations[id].is_none()
                        && rings.iter().fold(false, |result, ring| {
                            result
                                ^ ring.windows(2).fold(false, |hit, edge| {
                                    hit ^ crosses(edge[0], edge[1], node.point)
                                })
                        }))
                    .then_some(id)
                })
                .collect::<Vec<_>>();
            if selected.is_empty() {
                continue;
            }
            let mut cells = vec![-1; selected.len()];
            if layer == "2D Flow Area" {
                let record = areas
                    .get(index)
                    .context("2D perimeter lacks an attribute row")?;
                let area = geom.read_area_parts(Some(&record.name), AreaParts::TOPOLOGY)?;
                let faces = FacePolylines::from_area(&area)?;
                let count =
                    usize::try_from(record.cell_count.context("missing real 2D cell count")?)?;
                ensure!(
                    count <= area.cells_face_and_orientation.info.len(),
                    "2D cell count exceeds topology"
                );
                for (&id, cell) in selected.iter().zip(&mut cells) {
                    let p = pipes.nodes[id].point;
                    for (index, &[offset, count]) in area.cells_face_and_orientation.info[..count]
                        .iter()
                        .enumerate()
                    {
                        if contains_cell(&area, &faces, [offset, count], p)? {
                            *cell = i32::try_from(index)?;
                            break;
                        }
                    }
                }
            }
            for (id, cell) in selected.into_iter().zip(cells) {
                locations[id] = Some(Surface {
                    layer,
                    index: i32::try_from(index)?,
                    cell,
                });
            }
        }
    }
    Ok(locations)
}

pub(crate) fn cell_edges<'a>(
    area: &'a Area2D,
    faces: &'a FacePolylines,
    [offset, count]: [i32; 2],
) -> Result<impl Iterator<Item = [Point; 2]> + 'a> {
    let indices = range(&area.cells_face_and_orientation.values, offset, count)?;
    ensure!(
        indices.iter().all(|&[face, _]| face >= 0),
        "invalid cell face index"
    );
    Ok(indices
        .iter()
        .flat_map(|&[face, _]| faces.points(face as usize).windows(2).map(|w| [w[0], w[1]])))
}

pub(crate) fn contains_cell(
    area: &Area2D,
    faces: &FacePolylines,
    span: [i32; 2],
    point: Point,
) -> Result<bool> {
    Ok(cell_edges(area, faces, span)?.fold(false, |inside, [a, b]| inside ^ crosses(a, b, point)))
}

fn range<T>(values: &[T], start: i32, count: i32) -> Result<&[T]> {
    let start = usize::try_from(start)?;
    values
        .get(start..start + usize::try_from(count)?)
        .context("invalid surface topology range")
}

fn crosses(mut a: Point, mut b: Point, p: Point) -> bool {
    if a[0] > b[0] {
        std::mem::swap(&mut a, &mut b);
    }
    a[0] <= p[0] && p[0] < b[0] && p[1] > a[1] + (p[0] - a[0]) / (b[0] - a[0]) * (b[1] - a[1])
}
