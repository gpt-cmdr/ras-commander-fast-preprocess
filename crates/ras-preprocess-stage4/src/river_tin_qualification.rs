//! Independent read-only qualification of interpolation-strip areas.

#[path = "river_tin_qualification/laplace.rs"]
mod laplace;

use std::{io, path::Path};

use crate::scaffold::invalid;

fn packed_range(start: i32, count: i32, cursor: usize) -> io::Result<std::ops::Range<usize>> {
    let (start, count) = (
        usize::try_from(start).map_err(invalid)?,
        usize::try_from(count).map_err(invalid)?,
    );
    if start != cursor {
        return Err(invalid("interpolation strips must be packed in order"));
    }
    let end = start
        .checked_add(count)
        .ok_or_else(|| invalid("interpolation strip range overflows"))?;
    Ok(start..end)
}

fn strip_areas(
    rows: &[[i32; 4]],
    points: &[[f64; 4]],
    triangles: &[[i32; 3]],
) -> io::Result<Vec<f32>> {
    let mut point_cursor = 0;
    let mut triangle_cursor = 0;
    let mut areas = Vec::with_capacity(rows.len());
    for &[ps, pn, ts, tn] in rows {
        let pr = packed_range(ps, pn, point_cursor)?;
        let tr = packed_range(ts, tn, triangle_cursor)?;
        point_cursor = pr.end;
        triangle_cursor = tr.end;
        let strip = points
            .get(pr)
            .ok_or_else(|| invalid("interpolation point range is out of bounds"))?;
        let mut area = 0.0;
        for &indices in triangles
            .get(tr)
            .ok_or_else(|| invalid("interpolation triangle range is out of bounds"))?
        {
            let vertex = |index| {
                let index = usize::try_from(index).map_err(invalid)?;
                strip.get(index).ok_or_else(|| {
                    invalid("interpolation triangle references a point outside its strip")
                })
            };
            let (a, b, c) = (
                vertex(indices[0])?,
                vertex(indices[1])?,
                vertex(indices[2])?,
            );
            area += ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs() * 0.5;
        }
        let area = area as f32;
        if !area.is_finite() {
            return Err(invalid(
                "interpolation area is outside the finite f32 range",
            ));
        }
        areas.push(area);
    }
    if point_cursor != points.len() || triangle_cursor != triangles.len() {
        return Err(invalid("interpolation strip rows do not cover the inputs"));
    }
    Ok(areas)
}

#[test]
fn interpolated_areas_use_local_indices_and_unsigned_xy_area() -> io::Result<()> {
    let points = [
        [1000.0, 1000.0, 1.0, -2.0],
        [1003.0, 1000.0, 0.0, 0.0],
        [1000.0, 1004.0, 0.0, 2.0],
        [2000.0, 2000.0, 0.0, -2.0],
        [2005.0, 2000.0, 1.0, 0.0],
        [2000.0, 2002.0, 1.0, 2.0],
    ];
    let rows = [[0, 3, 0, 1], [3, 3, 1, 1]];
    assert_eq!(
        strip_areas(&rows, &points, &[[0, 1, 2], [0, 2, 1]])?,
        [6.0, 5.0]
    );
    for invalid in [[0, 2, 3], [-1, 2, 1], [3, 4, 5]] {
        assert!(strip_areas(&rows, &points, &[[0, 1, 2], invalid]).is_err());
    }
    assert!(
        strip_areas(
            &[[0, 3, 0, 1], [2, 3, 1, 1]],
            &points,
            &[[0, 1, 2], [0, 2, 1]]
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn interpolation_strip_areas_match_reference_tin() -> Result<(), Box<dyn std::error::Error>> {
    let Some(path) = std::env::var_os("RAS_PREPROCESS_C3_TIN_REFERENCE") else {
        return Ok(());
    };
    let hdf = hdf5_reader::Hdf5File::open(Path::new(&path))?;
    let group = hdf.group("/Geometry/Cross Section Interpolation Surfaces")?;
    let info = group.dataset("TIN Info")?.read_array::<i32>()?;
    let points = group.dataset("TIN Points")?.read_array::<f64>()?;
    let triangles = group.dataset("TIN Triangles")?.read_array::<i32>()?;
    let expected = group.dataset("Areas")?.read_array::<f32>()?;
    assert_eq!(info.shape().get(1), Some(&4));
    assert_eq!(points.shape().get(1), Some(&4));
    assert_eq!(triangles.shape().get(1), Some(&3));
    let points = points
        .as_slice()
        .ok_or("points must be contiguous")?
        .as_chunks::<4>()
        .0;
    let rows = info
        .as_slice()
        .ok_or("info must be contiguous")?
        .as_chunks::<4>()
        .0;
    let triangles = triangles
        .as_slice()
        .ok_or("triangles must be contiguous")?
        .as_chunks::<3>()
        .0;
    let areas = strip_areas(rows, points, triangles)?;
    assert_eq!(areas.len(), expected.len());
    for (index, (actual, native)) in areas.into_iter().zip(&expected).enumerate() {
        assert_eq!(actual.to_bits(), native.to_bits(), "strip {index}");
    }
    Ok(())
}
