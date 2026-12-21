//! Manning's n calibration regions: `Geometry/Land Cover (Manning's n)` (workstream R2).
//!
//! HEC-RAS 7.0.2 writes, for the regions of the plain text's `LCMann Region` records:
//! - `Attributes` (`Name`, `2D Area Name`), `Polygon Info`, `Polygon Parts`, `Polygon Points`
//!   (each region one part, closed by repeating its first point);
//! - `Calibration Table`: one row per land-cover class of the associated layer, in layer order
//!   (without an association: an empty-named row, then the `LCMann Table` names), with
//!   `Land Cover Name`, `Base Manning's n Value` (the `LCMann Table` value of that name, else
//!   NaN) and one column per region (the region table value of that name, else NaN);
//! - `Internal Cells` (`Region ID`, `Cell Index`): the real cells of the region's 2D area whose
//!   centre the region contains; `Internal Faces` (both cells of the face internal) and
//!   `External Faces` (exactly one), in face order, region by region.
//!
//! Measured on Muncie g04 (native 7.0.2, two runs, and 7.0.1) and on the workstream T two-area
//! case (Bald Eagle g11, 7.0.1): the region's `2D Area Name` is the first 2D area holding one of
//! its cells, and membership is listed for that area only, with area-local indexes.
//!
//! `Internal Cells` order: native
//! queries the mesh cell spatial index ([`CellBinIndex`]) with the region polygon and keeps, in
//! query order, the cells whose centre the region contains. It does not sort. 7.0.2 sorts each
//! bin ascending; 7.0.1 captures can have different orders within the same bin. The engine
//! follows 7.0.2 and retains the bin IDs for 7.0.1 comparisons.

use std::path::Path;

use ras_commander_fast_preprocess_core::cell_polygon::MeshTopology;
use ras_commander_fast_preprocess_core::landcover::RegionPolygon;
use ras_commander_fast_preprocess_core::polygon_raster::RasterGrid;
use ras_commander_fast_preprocess_hdf::landcover::LAND_COVER_GROUP;
use ras_commander_fast_preprocess_hdf::regions::read_land_cover_text_for_profile;
use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf};

use crate::stage2::{PlainLayer, Stage2Error, Stage2Result, layer_hdf_of, resolve_association};

/// The `Geometry/Land Cover (Manning's n)` products.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LandCoverRegions {
    /// `plain-text` (the `.g##` `LCMann` records and the land-cover layer) or `hdf` (the
    /// regions and calibration table already stored in the geometry HDF).
    pub source: &'static str,
    /// `(Name, 2D Area Name)` per region.
    pub attributes: Vec<(String, String)>,
    /// Region rings, closed, one part per region.
    pub polygons: Vec<Vec<Vec<[f64; 2]>>>,
    /// Calibration rows: `(Land Cover Name, Base Manning's n Value, one value per region)`.
    pub calibration: Vec<(String, f32, Vec<f32>)>,
    /// `(Region ID, Cell Index)`, `(Region ID, Face Index)`.
    pub internal_cells: Vec<[i32; 2]>,
    pub internal_faces: Vec<[i32; 2]>,
    pub external_faces: Vec<[i32; 2]>,
    /// The spatial-index bin each `internal_cells` row was listed from (not written; lets a
    /// 7.0.1 file, unsorted within a bin, be compared bin by bin).
    pub internal_cell_bins: Vec<u32>,
}

/// .NET `float.NaN`.
const NET_NAN: f32 = f32::from_bits(0xFFC0_0000);

fn err(e: impl std::fmt::Display) -> Stage2Error {
    Stage2Error(e.to_string())
}

fn close(mut ring: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
    if ring.first() != ring.last() || ring.len() == 1 {
        if let Some(&p) = ring.first() {
            ring.push(p);
        }
    }
    ring
}

/// The land-cover classes of the geometry's land-cover layer, in layer order.
fn layer_classes(g: &GeometryHdf) -> Stage2Result<Option<Vec<String>>> {
    let dir = g.path().parent().map(Path::to_path_buf).unwrap_or_default();
    let geom_attrs = g
        .file()
        .group("Geometry")
        .ok()
        .and_then(|gr| gr.attributes().ok())
        .map(|at| ras_commander_fast_preprocess_hdf::attrs::decode_attributes(&at))
        .unwrap_or_default();
    let mut reference = geom_attrs
        .get("Land Cover Filename")
        .and_then(|v| v.as_str())
        .map(str::to_string);
    if reference.is_none() {
        for name in g.area_names().map_err(err)? {
            let a = g
                .read_area_parts(Some(&name), AreaParts::TOPOLOGY)
                .map_err(err)?;
            if let Some(r) = a
                .attributes
                .raw
                .get("Land Cover Filename")
                .and_then(|v| v.as_str())
            {
                reference = Some(r.to_string());
                break;
            }
        }
    }
    let Some(reference) = reference.filter(|r| !r.trim().is_empty()) else {
        return Ok(None);
    };
    let path = layer_hdf_of(resolve_association(&dir, &reference));
    if !path.is_file() {
        return Ok(None);
    }
    let layer = PlainLayer::open(&path)?;
    Ok(Some(layer.layer.classification.names.clone()))
}

/// Compute `Geometry/Land Cover (Manning's n)` for geometry `g`; `None` when the geometry has no
/// calibration region (neither in the plain text beside it nor in the HDF).
pub fn compute_land_cover_regions(g: &GeometryHdf) -> Stage2Result<Option<LandCoverRegions>> {
    let version = g.root_attributes().map_err(err)?.file_version;
    let text = read_land_cover_text_for_profile(g.path(), version.as_deref()).map_err(err)?;
    compute_regions(g, text.as_ref())
}

/// Compute membership and calibration tables from an explicit authored geometry.
pub fn compute_land_cover_regions_from_text(
    g: &GeometryHdf,
    text: &ras_commander_fast_preprocess_hdf::regions::TextLandCover,
) -> Stage2Result<Option<LandCoverRegions>> {
    compute_regions(g, Some(text))
}

fn compute_regions(
    g: &GeometryHdf,
    text: Option<&ras_commander_fast_preprocess_hdf::regions::TextLandCover>,
) -> Stage2Result<Option<LandCoverRegions>> {
    let mut out = LandCoverRegions::default();
    let mut names: Vec<String> = Vec::new();
    match text.filter(|t| !t.regions.is_empty()) {
        Some(t) => {
            out.source = "plain-text";
            // With a land-cover association the rows are the layer's classes; without one
            // (Muncie g04) an empty-named row, then the `LCMann Table` names in text order.
            let classes = match layer_classes(g)? {
                Some(c) => c,
                None => std::iter::once(String::new())
                    .chain(
                        t.base
                            .iter()
                            .filter(|r| !r.0.is_empty())
                            .map(|r| r.0.clone()),
                    )
                    .collect(),
            };
            for r in &t.regions {
                names.push(r.name.clone());
                out.polygons.push(vec![close(r.polygon.clone())]);
            }
            // A missing value is.NET `float.NaN`, as native writes it.
            let find = |rows: &[(String, f32)], n: &str| {
                rows.iter()
                    .find(|(k, _)| k == n)
                    .map(|r| r.1)
                    .unwrap_or(NET_NAN)
            };
            out.calibration = classes
                .iter()
                .map(|c| {
                    (
                        c.clone(),
                        find(&t.base, c),
                        t.regions.iter().map(|r| find(&r.table, c)).collect(),
                    )
                })
                .collect();
        }
        None => {
            let Some(cal) = g.land_cover_calibration().map_err(err)? else {
                return Ok(None);
            };
            if cal.regions.is_empty() {
                return Ok(None);
            }
            out.source = "hdf";
            names = cal.regions.iter().map(|r| r.0.clone()).collect();
            out.polygons = cal
                .region_polygons
                .iter()
                .map(|rings| rings.iter().cloned().map(close).collect())
                .collect();
            let cols: Vec<usize> = names
                .iter()
                .enumerate()
                .map(|(i, n)| cal.region_columns.iter().position(|c| c == n).unwrap_or(i))
                .collect();
            out.calibration = cal
                .rows
                .iter()
                .map(|(n, b, v)| {
                    (
                        n.clone(),
                        *b,
                        cols.iter()
                            .map(|&c| v.get(c).copied().unwrap_or(NET_NAN))
                            .collect(),
                    )
                })
                .collect();
        }
    }

    // Membership: the first 2D area holding a cell of the region, area-local indexes.
    let areas = g.area_names().map_err(err)?;
    let mut area_data = Vec::with_capacity(areas.len());
    for name in &areas {
        let a = g
            .read_area_parts(Some(name), AreaParts::TOPOLOGY)
            .map_err(err)?;
        let real = a
            .record
            .as_ref()
            .and_then(|r| r.cell_count)
            .map(|c| c as usize)
            .or_else(|| a.infer_real_cell_count())
            .unwrap_or(a.cells_center_coordinate.len());
        area_data.push(a_with_real(a, real));
    }
    let mut index: Vec<Option<CellBinIndex>> = (0..areas.len()).map(|_| None).collect();
    for (rid, (name, rings)) in names.iter().zip(&out.polygons).enumerate() {
        let polygon = RegionPolygon::native_unordered(rings);
        let mut area_name = areas.first().cloned().unwrap_or_default();
        for (ai, (a, real)) in area_data.iter().enumerate() {
            // Classification stays in cell ID order, independently of the ordered bin query.
            let inside = polygon.contains_many_unordered(&a.cells_center_coordinate[..*real]);
            if !inside.iter().any(|&b| b) {
                continue;
            }
            area_name = areas[ai].clone();
            let id = rid as i32;
            if index[ai].is_none() {
                index[ai] = Some(CellBinIndex::build(a, *real)?);
            }
            let order = index[ai]
                .as_ref()
                .expect("built")
                .query(&converted_ring(rings));
            let mut listed = vec![false; *real];
            for (c, b) in order {
                if c < *real && inside[c] && !listed[c] {
                    listed[c] = true;
                    out.internal_cells.push([id, c as i32]);
                    out.internal_cell_bins.push(b);
                }
            }
            // Every contained cell lies in a bin the region flags; this is only a safety net.
            for c in (0..*real).filter(|&c| inside[c] && !listed[c]) {
                out.internal_cells.push([id, c as i32]);
                out.internal_cell_bins.push(u32::MAX);
            }
            let cell_in = |c: i32| c >= 0 && (c as usize) < *real && inside[c as usize];
            if let Some(fc) = &a.faces_cell_indexes {
                for (f, cells) in fc.iter().enumerate() {
                    match (cell_in(cells[0]), cell_in(cells[1])) {
                        (true, true) => out.internal_faces.push([id, f as i32]),
                        (true, false) | (false, true) => out.external_faces.push([id, f as i32]),
                        _ => {}
                    }
                }
            }
            break;
        }
        out.attributes.push((name.clone(), area_name));
    }
    Ok(Some(out))
}

/// The Geospatial single ring of a region: all parts concatenated, the last point
/// dropped (the ring type closes itself).
fn converted_ring(parts: &[Vec<[f64; 2]>]) -> Vec<[f64; 2]> {
    let mut r: Vec<[f64; 2]> = parts.iter().flatten().copied().collect();
    if r.len() > 1 {
        r.pop();
    }
    r
}

/// The mesh cell spatial index RAS Mapper queries for "cells under a polygon" (R2-1).
///
/// - Extent: the area's `Extents` attribute (min X, max X, min Y, max Y).
/// - Bins: round(N / 32), ties to even, clamped to 1..=4096, where N counts the virtual cells
///   too (`Cells Center Coordinate` length), laid out by the 10,000-pixel raster rule
///   ([`RasterGrid::fit`]: Ã—1.01, centred). Muncie g04: 180 bins, 9 Ã— 18 of 449.35 ft.
/// - Each real cell is listed in every bin its polygon (face-point ring with the faces'
///   perimeter points) partially covers, in ascending cell order (7.0.2 sorts each bin).
pub struct CellBinIndex {
    grid: RasterGrid,
    bins: Vec<Vec<u32>>,
}

impl CellBinIndex {
    pub fn build(a: &ras_commander_fast_preprocess_hdf::Area2D, real: usize) -> Stage2Result<Self> {
        let fp = &a.facepoints_coordinate;
        let [min_x, max_x, min_y, max_y] = match a.attributes.extents.as_deref() {
            Some(&[x0, x1, y0, y1]) => [x0, x1, y0, y1],
            // Without the attribute: the face points' extent (no native file lacks it).
            _ => fp.iter().fold(
                [
                    f64::INFINITY,
                    f64::NEG_INFINITY,
                    f64::INFINITY,
                    f64::NEG_INFINITY,
                ],
                |m, p| {
                    [
                        m[0].min(p[0]),
                        m[1].max(p[0]),
                        m[2].min(p[1]),
                        m[3].max(p[1]),
                    ]
                },
            ),
        };
        let n_all = a.cells_center_coordinate.len();
        let bins = (n_all as f64 / 32.0).round_ties_even().clamp(1.0, 4096.0) as i32;
        let grid = RasterGrid::fit(bins, max_x, min_x, max_y, min_y);
        let topo = MeshTopology {
            cell_face_info: &a.cells_face_and_orientation.info,
            cell_face_values: &a.cells_face_and_orientation.values,
            face_facepoints: &a.faces_facepoint_indexes,
            face_cells: a
                .faces_cell_indexes
                .as_deref()
                .ok_or_else(|| Stage2Error("no Faces Cell Indexes".into()))?,
            facepoint_xy: fp,
            face_perimeter_info: a.faces_perimeter.as_ref().map(|t| t.info.as_slice()),
            face_perimeter_values: a.faces_perimeter.as_ref().map(|t| t.values.as_slice()),
        };
        let mut out = vec![Vec::new(); grid.cell_count()];
        let mut ring = Vec::new();
        let mut flags = vec![false; grid.cell_count()];
        let mut touched = Vec::new();
        for c in 0..real.min(topo.cell_count()) {
            topo.cell_ring(c, &mut ring).map_err(err)?;
            if ring.is_empty() {
                continue;
            }
            partial_cover(&grid, &ring, &mut flags, &mut touched);
            for &b in &touched {
                out[b].push(c as u32);
                flags[b] = false;
            }
            touched.clear();
        }
        Ok(Self { grid, bins: out })
    }

    /// The bin grid.
    pub fn grid(&self) -> &RasterGrid {
        &self.grid
    }

    /// Cells under `ring` in native query order: the bins the ring partially covers in bin
    /// index order (rows from the top, columns left to right), each bin's cells in stored
    /// order, the first occurrence kept (LINQ `Distinct`).
    pub fn query(&self, ring: &[[f64; 2]]) -> Vec<(usize, u32)> {
        let mut flags = vec![false; self.grid.cell_count()];
        let mut touched = Vec::new();
        partial_cover(&self.grid, ring, &mut flags, &mut touched);
        let mut seen = std::collections::HashSet::new();
        let mut order = Vec::new();
        for (b, cells) in self.bins.iter().enumerate() {
            if !flags[b] {
                continue;
            }
            for &c in cells {
                if seen.insert(c) {
                    order.push((c as usize, b as u32));
                }
            }
        }
        order
    }
}

/// Flag the bins of `grid` that the ring (implicitly closed) partially covers: the open bin
/// meets an edge or holds a vertex, or the bin centre lies inside the ring (evenâ€“odd). For a
/// simple ring this is "intersection area > 0": a ring touching a bin only along its edge or at
/// a corner does not flag it.
/// Newly flagged bins are appended to `touched`.
fn partial_cover(
    grid: &RasterGrid,
    ring: &[[f64; 2]],
    flags: &mut [bool],
    touched: &mut Vec<usize>,
) {
    let n = ring.len();
    if n == 0 || grid.rows <= 0 || grid.cols <= 0 {
        return;
    }
    let mut flag = |r: i32, c: i32, flags: &mut [bool]| {
        let b = grid.cell_index(r, c) as usize;
        if !flags[b] {
            flags[b] = true;
            touched.push(b);
        }
    };
    let inside_open = |r: i32, c: i32, x: f64, y: f64| {
        x > grid.cell_min_x(c)
            && x < grid.cell_max_x(c)
            && y > grid.cell_min_y(r)
            && y < grid.cell_max_y(r)
    };
    let clamp_rows = |a: i32, b: i32| (a.max(0), b.min(grid.rows - 1));
    let clamp_cols = |a: i32, b: i32| (a.max(0), b.min(grid.cols - 1));
    let (mut bx0, mut bx1, mut by0, mut by1) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    // Bin long rings' scanline crossings during the edge sweep. Tiny cell rings use
    // a direct scan to avoid allocating a row table for each cell.
    let mut row_crossings = (n >= 128).then(|| vec![Vec::new(); grid.rows as usize]);
    for i in 0..n {
        let p = ring[i];
        let q = ring[(i + 1) % n];
        bx0 = bx0.min(p[0]);
        bx1 = bx1.max(p[0]);
        by0 = by0.min(p[1]);
        by1 = by1.max(p[1]);
        let w = grid.row_col_range(
            p[0].min(q[0]),
            p[0].max(q[0]),
            p[1].min(q[1]),
            p[1].max(q[1]),
        );
        let (r0, r1) = clamp_rows(w.min_row, w.max_row);
        let (c0, c1) = clamp_cols(w.min_col, w.max_col);
        for r in r0..=r1 {
            if let Some(xs) = &mut row_crossings {
                let y = grid.cell_center_y(r);
                if (p[1] > y) != (q[1] > y) {
                    xs[r as usize].push(p[0] + (y - p[1]) / (q[1] - p[1]) * (q[0] - p[0]));
                }
            }
            for c in c0..=c1 {
                if flags[grid.cell_index(r, c) as usize] {
                    continue;
                }
                if inside_open(r, c, p[0], p[1]) || segment_crosses_open(grid, r, c, p, q) {
                    flag(r, c, flags);
                }
            }
        }
    }
    // Bins wholly inside the ring: evenâ€“odd scanline at each bin row's centre.
    let w = grid.row_col_range(bx0, bx1, by0, by1);
    let (r0, r1) = clamp_rows(w.min_row, w.max_row);
    let (c0, c1) = clamp_cols(w.min_col, w.max_col);
    let mut xs = Vec::new();
    for r in r0..=r1 {
        let y = grid.cell_center_y(r);
        let crossings = if let Some(rows) = &mut row_crossings {
            &mut rows[r as usize]
        } else {
            xs.clear();
            for i in 0..n {
                let p = ring[i];
                let q = ring[(i + 1) % n];
                if (p[1] > y) != (q[1] > y) {
                    xs.push(p[0] + (y - p[1]) / (q[1] - p[1]) * (q[0] - p[0]));
                }
            }
            &mut xs
        };
        crossings.sort_by(f64::total_cmp);
        for pair in crossings.chunks_exact(2) {
            for c in c0..=c1 {
                let x = grid.cell_center_x(c);
                if x > pair[0] && x < pair[1] {
                    flag(r, c, flags);
                }
            }
        }
    }
}

/// Whether segment `p`â€“`q` passes through the open interior of bin `(r, c)`: Liangâ€“Barsky clip
/// to the closed bin, then the clipped piece's midpoint strictly inside.
fn segment_crosses_open(grid: &RasterGrid, r: i32, c: i32, p: [f64; 2], q: [f64; 2]) -> bool {
    let (x0, x1, y0, y1) = (
        grid.cell_min_x(c),
        grid.cell_max_x(c),
        grid.cell_min_y(r),
        grid.cell_max_y(r),
    );
    let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
    let (mut t0, mut t1) = (0.0f64, 1.0f64);
    for (pk, qk) in [
        (-dx, p[0] - x0),
        (dx, x1 - p[0]),
        (-dy, p[1] - y0),
        (dy, y1 - p[1]),
    ] {
        if pk == 0.0 {
            if qk < 0.0 {
                return false;
            }
        } else {
            let t = qk / pk;
            if pk < 0.0 {
                t0 = t0.max(t);
            } else {
                t1 = t1.min(t);
            }
        }
    }
    if t0 >= t1 {
        return false;
    }
    let tm = 0.5 * (t0 + t1);
    let (mx, my) = (p[0] + tm * dx, p[1] + tm * dy);
    mx > x0 && mx < x1 && my > y0 && my < y1
}

fn a_with_real(
    a: ras_commander_fast_preprocess_hdf::Area2D,
    real: usize,
) -> (ras_commander_fast_preprocess_hdf::Area2D, usize) {
    let real = real.min(a.cells_center_coordinate.len());
    (a, real)
}

/// Fixed-length string field width: the longest value (at least 1).
fn width<'a>(v: impl Iterator<Item = &'a str>) -> usize {
    v.map(str::len).max().unwrap_or(0).max(1)
}

fn put_str(out: &mut Vec<u8>, s: &str, w: usize) {
    let b = s.as_bytes();
    out.extend_from_slice(&b[..b.len().min(w)]);
    out.extend(std::iter::repeat_n(0u8, w.saturating_sub(b.len())));
}

/// One dataset of the group: `(name, dtype, shape, little-endian bytes)`. Compound dtypes are
/// `[(field, dtype),...]` in NumPy notation; records are packed, strings null-padded.
pub type RegionDataset = (String, String, Vec<usize>, Vec<u8>);

impl LandCoverRegions {
    /// The datasets HEC-RAS writes under [`LAND_COVER_GROUP`], in its stored order.
    pub fn datasets(&self) -> Vec<RegionDataset> {
        let mut v = Vec::new();
        let (wn, wa) = (
            width(self.attributes.iter().map(|a| a.0.as_str())),
            width(self.attributes.iter().map(|a| a.1.as_str())),
        );
        let mut b = Vec::new();
        for (n, a) in &self.attributes {
            put_str(&mut b, n, wn);
            put_str(&mut b, a, wa);
        }
        v.push((
            "Attributes".into(),
            format!("[('Name', 'S{wn}'), ('2D Area Name', 'S{wa}')]"),
            vec![self.attributes.len()],
            b,
        ));
        let wl = width(self.calibration.iter().map(|r| r.0.as_str()));
        let mut fields =
            format!("[('Land Cover Name', 'S{wl}'), (\"Base Manning's n Value\", '<f4')");
        for (n, _) in &self.attributes {
            let field = n
                .replace('\\', "\\\\")
                .replace('\'', "\\'")
                .replace('\r', "\\r")
                .replace('\n', "\\n");
            fields.push_str(&format!(", ('{field}', '<f4')"));
        }
        fields.push(']');
        let mut b = Vec::new();
        for (n, base, regs) in &self.calibration {
            put_str(&mut b, n, wl);
            b.extend_from_slice(&base.to_le_bytes());
            for r in regs {
                b.extend_from_slice(&r.to_le_bytes());
            }
        }
        v.push((
            "Calibration Table".into(),
            fields,
            vec![self.calibration.len()],
            b,
        ));
        let pairs = |name: &str, field: &str, rows: &[[i32; 2]]| -> RegionDataset {
            let mut b = Vec::with_capacity(rows.len() * 8);
            for r in rows {
                b.extend_from_slice(&r[0].to_le_bytes());
                b.extend_from_slice(&r[1].to_le_bytes());
            }
            (
                name.into(),
                format!("[('Region ID', '<i4'), ('{field}', '<i4')]"),
                vec![rows.len()],
                b,
            )
        };
        v.push(pairs("External Faces", "Face Index", &self.external_faces));
        v.push(pairs("Internal Cells", "Cell Index", &self.internal_cells));
        v.push(pairs("Internal Faces", "Face Index", &self.internal_faces));
        let (mut info, mut parts, mut pts) = (Vec::new(), Vec::new(), Vec::new());
        let (mut p0, mut part0) = (0i32, 0i32);
        for rings in &self.polygons {
            let n: i32 = rings.iter().map(|r| r.len() as i32).sum();
            info.extend([p0, n, part0, rings.len() as i32]);
            let mut s = 0i32;
            for r in rings {
                parts.extend([s, r.len() as i32]);
                s += r.len() as i32;
                pts.extend(r.iter().flat_map(|p| [p[0], p[1]]));
            }
            p0 += n;
            part0 += rings.len() as i32;
        }
        let i4 = |x: &[i32]| x.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<u8>>();
        v.push((
            "Polygon Info".into(),
            "<i4".into(),
            vec![self.polygons.len(), 4],
            i4(&info),
        ));
        v.push((
            "Polygon Parts".into(),
            "<i4".into(),
            vec![parts.len() / 2, 2],
            i4(&parts),
        ));
        v.push((
            "Polygon Points".into(),
            "<f8".into(),
            vec![pts.len() / 2, 2],
            pts.iter().flat_map(|v| v.to_le_bytes()).collect(),
        ));
        v
    }

    /// The full HDF path of dataset `name` of the group.
    pub fn path(name: &str) -> String {
        format!("{LAND_COVER_GROUP}/{name}")
    }
}
