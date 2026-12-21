//! Stage 2 classification products and the
//! `Composite LC` cell-average kernel.
//!
//! Families: Infiltration (SCS, Deficit & Constant, Green-Ampt), Percent Impervious,
//! Sediment Bed Material, Porosity and Spiral Intensity Source Factor. Each family writes, under
//! `Geometry/2D Flow Areas/<area>/<Association>`, one f32 dataset per (filtered) parameter over
//! the real cells, then `Cell Center Classifications` (i32, real cells) and
//! `Face Center Classifications` (i32, faces).
//!
//! Without `Composite LC` the cell values are point samples at the cell centres. With it they
//! are per-cell averages over the cell's Stage 4 sub-grid ([`composite_cell`]); the face
//! classifications stay point samples at the face chord midpoints either way.
//!
//! The composite arithmetic is deliberately the native one: an `f32` running sum over masked,
//! valid pixels in row-major order divided by the `i32` count converted to `f32` (0/0 = NaN),
//! and a class mode counted by classifier index whose ties go to the lowest index.

use crate::landcover::{
    Classification, ManningsTable, NO_DATA, ParameterTable, RegionPolygon, SourceGrid,
    is_valid_value,
};
use crate::polygon_raster::{Polygon, RasterGrid, RasterizeScratch};

/// A classification association family and its stored group name.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Family {
    Infiltration,
    PercentImpervious,
    SedimentBedMaterial,
    Porosity,
    SpiralIntensity,
}

impl Family {
    /// the association name: the area attribute prefix and the subgroup name.
    pub fn association_name(self) -> &'static str {
        match self {
            Self::Infiltration => "Infiltration",
            Self::PercentImpervious => "Percent Impervious",
            Self::SedimentBedMaterial => "Sediment Bed Material",
            Self::Porosity => "Porosity",
            Self::SpiralIntensity => "Spiral Intensity Source Factor",
        }
    }

    /// The parameter filter the native pass applies (`None` keeps every parameter).
    pub fn parameter_filter(self) -> Option<&'static [&'static str]> {
        match self {
            Self::PercentImpervious => Some(&["Percent Impervious"]),
            Self::SpiralIntensity => Some(&["Spiral Intensity Source Factor"]),
            _ => None,
        }
    }
}

/// Infiltration method of a layer (`LC Type`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LayerType {
    ScsCurveNumber,
    DeficitConstant,
    GreenAmpt,
    Other,
}

impl LayerType {
    pub fn from_lc_type(lc_type: &str) -> Self {
        match lc_type.trim() {
            "InfiltrationSCSCurveNumber" => Self::ScsCurveNumber,
            "InfiltrationDeficitConstantLoss" => Self::DeficitConstant,
            "InfiltrationGreenAmpt" => Self::GreenAmpt,
            _ => Self::Other,
        }
    }

    /// Parameters a missing value does not fail. In 7.0.1 only SCS has one: the Green-Ampt
    /// branch re-tests the SCS type, so every Green-Ampt variable is mandatory (defect D-2).
    pub fn optional_parameters(self) -> &'static [&'static str] {
        match self {
            Self::ScsCurveNumber => &["Minimum Infiltration Rate"],
            _ => &[],
        }
    }

    /// The optional parameters with defect D-2 corrected: Green-Ampt's `Residual Soil Water
    /// Content` and `Pore Size Distribution Index` (the list its branch was meant to use).
    pub fn intended_optional_parameters(self) -> &'static [&'static str] {
        match self {
            Self::GreenAmpt => &[
                "Residual Soil Water Content",
                "Pore Size Distribution Index",
            ],
            other => other.optional_parameters(),
        }
    }
}

/// Native "roughly contains" name match used by the parameter filter (case-insensitive,
/// surrounding whitespace ignored).
pub fn roughly_contains(haystack: &str, needle: &str) -> bool {
    haystack
        .trim()
        .to_lowercase()
        .contains(&needle.trim().to_lowercase())
}

/// Per-class parameter values of one family, with optional override regions
/// (`values[region][p][class index]`, `None` = not overridden).
#[derive(Clone, Debug, Default)]
pub struct FamilyTable {
    pub classification: Classification,
    pub params: ParameterTable,
    pub regions: Vec<(RegionPolygon, Vec<Vec<Option<f32>>>)>,
}

impl FamilyTable {
    /// The Manning's n "family" of the composite pass: one parameter `ManningsN` with the
    /// base table and the calibration-region overrides.
    pub fn from_mannings(table: &ManningsTable) -> Self {
        Self {
            classification: table.classification.clone(),
            params: ParameterTable {
                names: vec!["ManningsN".into()],
                values: vec![table.base.clone()],
            },
            regions: table
                .regions
                .iter()
                .map(|r| (r.polygon.clone(), vec![r.per_class.clone()]))
                .collect(),
        }
    }

    /// Point value of parameter `p` for class `id` at `(x, y)`: the first containing region
    /// with a valid value, else the base value, else [`NO_DATA`].
    pub fn point_value(&self, p: usize, id: i32, x: f64, y: f64) -> f32 {
        let Some(ci) = self.classification.index_of_id(id) else {
            return NO_DATA;
        };
        for (poly, vals) in &self.regions {
            if let Some(v) = vals[p][ci]
                && is_valid_value(v)
                && poly.contains(x, y)
            {
                return v;
            }
        }
        let b = self.params.values[p][ci];
        if is_valid_value(b) { b } else { NO_DATA }
    }

    /// Whether calibration region `region_idx` supplies a per-class override for parameter `p`
    /// and class ID `id`.
    #[inline]
    pub fn has_region_value(&self, region_idx: usize, p: usize, id: i32) -> bool {
        let Some(ci) = self.classification.index_of_id(id) else {
            return false;
        };
        self.regions
            .get(region_idx)
            .and_then(|(_, vals)| vals.get(p))
            .and_then(|col| col.get(ci))
            .is_some_and(Option::is_some)
    }
}

/// Datasets of one family as the native writer emits them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FamilyOutput {
    /// `(parameter name, real-cell values)` in `Variables` column order, after the filter.
    pub parameters: Vec<(String, Vec<f32>)>,
    pub cell_classifications: Vec<i32>,
    pub face_classifications: Vec<i32>,
}

/// A mandatory parameter without a value in some real cells (the native pass fails).
#[derive(Clone, Debug, PartialEq)]
pub struct MissingParameter {
    pub parameter: String,
    /// The first ten offending cell indices.
    pub cells: Vec<usize>,
}

impl std::fmt::Display for MissingParameter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Parameter {} has no value for these cells ({:?})",
            self.parameter, self.cells
        )
    }
}

impl std::error::Error for MissingParameter {}

/// The cell-map writer: filter, mandatory check and dataset order.
pub fn write_family(
    param_names: &[String],
    cell_values: Vec<Vec<f32>>,
    cell_classifications: Vec<i32>,
    face_classifications: Vec<i32>,
    filter: Option<&[&str]>,
    optional: &[&str],
) -> Result<FamilyOutput, MissingParameter> {
    let mut parameters = Vec::new();
    for (name, values) in param_names.iter().zip(cell_values) {
        if let Some(filter) = filter
            && !filter.iter().any(|f| roughly_contains(name, f))
        {
            continue;
        }
        let is_optional = optional.iter().any(|o| o.eq_ignore_ascii_case(name.trim()));
        if !is_optional {
            let bad: Vec<usize> = values
                .iter()
                .enumerate()
                .filter(|(_, v)| **v == NO_DATA)
                .map(|(i, _)| i)
                .take(10)
                .collect();
            if !bad.is_empty() {
                return Err(MissingParameter {
                    parameter: name.clone(),
                    cells: bad,
                });
            }
        }
        parameters.push((name.clone(), values));
    }
    Ok(FamilyOutput {
        parameters,
        cell_classifications,
        face_classifications,
    })
}

/// Point-sampled family products: face classes at the chord midpoints, and (without
/// `Composite LC`) real-cell classes and parameter values at the cell centres.
pub fn sample_family_points(
    table: &FamilyTable,
    face_midpoints: &[[f64; 2]],
    cell_centers: &[[f64; 2]],
    mut class_at: impl FnMut(f64, f64) -> i32,
) -> (Vec<Vec<f32>>, Vec<i32>, Vec<i32>) {
    let face_ids = face_midpoints
        .iter()
        .map(|p| class_at(p[0], p[1]))
        .collect();
    let cell_ids: Vec<i32> = cell_centers.iter().map(|p| class_at(p[0], p[1])).collect();
    let values = (0..table.params.names.len())
        .map(|p| {
            cell_ids
                .iter()
                .zip(cell_centers)
                .map(|(id, c)| table.point_value(p, *id, c[0], c[1]))
                .collect()
        })
        .collect();
    (values, cell_ids, face_ids)
}

// ------------------------------------------------------------------ composite (CLC) kernel

/// Nearest-neighbour resample of a classification raster onto a cell sub-grid: each pixel
/// centre inside the source extent reads the source pixel ([`SourceGrid::nearest_pixel`]);
/// the others keep `nodata_id`. `read(row, col)` returns the source ID.
pub fn resample_nearest(
    grid: &RasterGrid,
    source: &SourceGrid,
    nodata_id: i32,
    mut read: impl FnMut(i64, i64) -> i32,
    out: &mut Vec<i32>,
) {
    out.clear();
    out.resize(grid.cell_count(), nodata_id);
    // `nearest_pixel` is separable: source columns per destination column, rows per row.
    let cols: Vec<Option<i64>> = (0..grid.cols)
        .map(|c| source.nearest_col(grid.cell_center_x(c)))
        .collect();
    for r in 0..grid.rows {
        let Some(sr) = source.nearest_row(grid.cell_center_y(r)) else {
            continue;
        };
        for (c, sc) in cols.iter().enumerate() {
            if let Some(sc) = *sc {
                out[grid.cell_index(r, c as i32) as usize] = read(sr, sc);
            }
        }
    }
}

/// A polygon prepared for the pixel-centre rasterizer: each ring of a region becomes one
/// closed native polygon.
#[derive(Clone, Debug, Default)]
pub struct RasterPolygon {
    pub rings: Vec<Polygon>,
}

impl RasterPolygon {
    pub fn from_region(region: &RegionPolygon) -> Self {
        Self {
            rings: region
                .rings
                .iter()
                .map(|r| Polygon::new(r.clone()))
                .collect(),
        }
    }

    /// Mark covered pixel centres; returns whether any were marked.
    pub fn rasterize(
        &self,
        grid: &RasterGrid,
        mask: &mut [bool],
        scratch: &mut RasterizeScratch,
    ) -> bool {
        let mut any = false;
        for ring in &self.rings {
            any |= ring.rasterize(grid, mask, scratch);
        }
        any
    }
}

/// Reusable buffers for painting polygons onto a sub-grid.
#[derive(Default, Debug)]
pub struct PaintScratch {
    pub mask: Vec<bool>,
    pub raster: RasterizeScratch,
}

/// Paint polygons onto `values` (row-major over `grid`) in ascending priority, so the
/// highest-priority polygon (index 0) wins: `polygons[k]` paints `value_of(k)` only at pixels
/// where `should_paint(k, px)` holds.
pub fn paint_polygons_if<T: Copy>(
    grid: &RasterGrid,
    polygons: &[RasterPolygon],
    mut value_of: impl FnMut(usize) -> T,
    mut should_paint: impl FnMut(usize, usize) -> bool,
    values: &mut [T],
    scratch: &mut PaintScratch,
) {
    let n = grid.cell_count();
    for k in (0..polygons.len()).rev() {
        if !polygons[k]
            .rings
            .iter()
            .any(|r| r.points.len() >= 2 && grid.overlaps(r.min_x, r.max_x, r.min_y, r.max_y))
        {
            continue;
        }
        scratch.mask.clear();
        scratch.mask.resize(n, false);
        if polygons[k].rasterize(grid, &mut scratch.mask, &mut scratch.raster) {
            let v = value_of(k);
            for (px, (dst, m)) in values.iter_mut().zip(&scratch.mask).enumerate() {
                if *m && should_paint(k, px) {
                    *dst = v;
                }
            }
        }
    }
}

/// Paint polygons onto `values` (row-major over `grid`) in ascending priority, so the
/// highest-priority polygon (index 0) wins: `polygons[k]` paints `value_of(k)`.
pub fn paint_polygons<T: Copy>(
    grid: &RasterGrid,
    polygons: &[RasterPolygon],
    value_of: impl FnMut(usize) -> T,
    values: &mut [T],
    scratch: &mut PaintScratch,
) {
    paint_polygons_if(grid, polygons, value_of, |_, _| true, values, scratch);
}

/// `f32` mean of the masked, valid values in row-major order (`sum / count as f32`; NaN when
/// nothing qualifies).
#[inline]
pub fn masked_mean(mask: &[bool], values: &[f32]) -> f32 {
    let mut sum = 0.0f32;
    let mut count: i32 = 0;
    for (v, m) in values.iter().zip(mask) {
        if *m && is_valid_value(*v) {
            sum += *v;
            count += 1;
        }
    }
    sum / count as f32
}

/// Class mode over the masked pixels by classifier index, skipping `skip`; the first index
/// with the strictly largest count wins (index 0 when nothing is counted).
pub fn masked_mode(
    mask: &[bool],
    class_index: &[u32],
    n_classes: usize,
    skip: Option<usize>,
    counts: &mut Vec<u32>,
) -> usize {
    counts.clear();
    counts.resize(n_classes.max(1), 0);
    for (ci, m) in class_index.iter().zip(mask) {
        let ci = *ci as usize;
        if *m && ci < n_classes && Some(ci) != skip {
            counts[ci] += 1;
        }
    }
    let mut best = 0;
    for (i, c) in counts.iter().enumerate() {
        if *c > counts[best] {
            best = i;
        }
    }
    best
}

/// One cell's composite products for a family.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CellComposite {
    /// One mean per parameter of the table, in table order.
    pub values: Vec<f32>,
    /// The modal class ID.
    pub class_id: i32,
}

/// Reusable per-thread buffers of [`composite_cell`].
#[derive(Default, Debug)]
pub struct CompositeScratch {
    sums: Vec<f32>,
    valid: Vec<i32>,
    counts: Vec<u32>,
}

/// The composite kernel for one cell and one family: `pixel_ids` are the classified IDs on
/// the cell's sub-grid (raster resample with classification polygons painted), `pixel_region`
/// the painted override region per pixel (`-1` = none), `mask` the cell polygon mask.
///
/// The per-pixel value is the base value of the class, replaced by any region entry for that
/// class (the composite path does not re-test the entry for [`NO_DATA`]). Each parameter is
/// the [`masked_mean`] of those values and the class is the [`masked_mode`] of the class
/// indices (skipping the nodata class); both are accumulated in one pass over the masked
/// pixels, in row-major order, so every parameter's `f32` sum adds the same values in the same
/// order as the separate passes would.
/// Returns the unlisted class ID if a masked pixel has no class entry and is not NoData.
pub fn composite_cell(
    table: &FamilyTable,
    mask: &[bool],
    pixel_ids: &[i32],
    pixel_region: Option<&[i16]>,
    scratch: &mut CompositeScratch,
    out: &mut CellComposite,
) -> Result<(), i32> {
    let n = pixel_ids.len().min(mask.len());
    let cls = &table.classification;
    let n_params = table.params.names.len();
    let n_classes = cls.len();
    let skip = cls.nodata_index();
    let CompositeScratch {
        sums,
        valid,
        counts,
    } = scratch;
    sums.clear();
    sums.resize(n_params, 0.0);
    valid.clear();
    valid.resize(n_params, 0);
    counts.clear();
    counts.resize(n_classes.max(1), 0);
    let base = &table.params.values;
    let region_at = |k: usize| pixel_region.map_or(-1, |r| r[k]);
    // Runs of masked pixels with one class and one region add the same values one after
    // another: the class is looked up once per run, and each parameter's sum still adds every
    // pixel's value in row-major order.
    let mut k = 0;
    while k < n {
        if !mask[k] {
            k += 1;
            continue;
        }
        let (id, r) = (pixel_ids[k], region_at(k));
        let mut e = k + 1;
        while e < n && mask[e] && pixel_ids[e] == id && region_at(e) == r {
            e += 1;
        }
        let run = e - k;
        k = e;
        let ci = match cls.index_of_id(id) {
            Some(index) => index,
            None if id == 0 => continue,
            None => return Err(id),
        };
        if Some(ci) != skip {
            counts[ci] += run as u32;
        }
        let region = if r >= 0 {
            table.regions.get(r as usize)
        } else {
            None
        };
        for p in 0..n_params {
            let v = match region.and_then(|(_, vals)| vals[p][ci]) {
                Some(v) => v,
                None => base[p][ci],
            };
            if is_valid_value(v) {
                let mut sum = sums[p];
                for _ in 0..run {
                    sum += v;
                }
                sums[p] = sum;
                valid[p] += run as i32;
            }
        }
    }
    out.values.clear();
    out.values
        .extend(sums.iter().zip(valid.iter()).map(|(s, c)| *s / *c as f32));
    let mut best = 0;
    for (i, c) in counts.iter().enumerate() {
        if *c > counts[best] {
            best = i;
        }
    }
    out.class_id = cls.ids.get(best).copied().unwrap_or(0);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mean_is_f32_and_empty_is_nan() {
        assert!(masked_mean(&[false, false], &[1.0, 2.0]).is_nan());
        assert_eq!(
            masked_mean(&[true, true, true], &[0.1, 0.2, NO_DATA]),
            (0.1f32 + 0.2f32) / 2.0
        );
    }

    #[test]
    fn mode_skips_nodata_and_breaks_ties_low() {
        let mut counts = Vec::new();
        let m = [true; 6];
        assert_eq!(
            masked_mode(&m, &[0, 0, 0, 2, 1, 2], 3, Some(0), &mut counts),
            2
        );
        assert_eq!(
            masked_mode(&m, &[0, 0, 1, 1, 2, 2], 3, Some(0), &mut counts),
            1
        );
        assert_eq!(masked_mode(&m, &[0; 6], 3, Some(0), &mut counts), 0);
    }

    #[test]
    fn writer_filters_and_fails_on_missing_mandatory() {
        let names = vec![
            "Curve Number".to_string(),
            "Minimum Infiltration Rate".to_string(),
        ];
        let ok = write_family(
            &names,
            vec![vec![1.0], vec![NO_DATA]],
            vec![1],
            vec![1],
            None,
            LayerType::ScsCurveNumber.optional_parameters(),
        );
        assert_eq!(ok.unwrap().parameters.len(), 2);
        let err = write_family(
            &names,
            vec![vec![NO_DATA], vec![1.0]],
            vec![1],
            vec![1],
            None,
            &[],
        );
        assert_eq!(err.unwrap_err().parameter, "Curve Number");
        let f = write_family(
            &names,
            vec![vec![1.0], vec![2.0]],
            vec![1],
            vec![1],
            Some(&["Curve"]),
            &[],
        )
        .unwrap();
        assert_eq!(f.parameters.len(), 1);
    }
}

/// The fused run-length kernel against the original per-parameter passes.
#[cfg(test)]
mod composite_reference {
    use super::*;
    /// The original kernel: one pass per parameter, then the mode.
    fn old(
        table: &FamilyTable,
        mask: &[bool],
        pixel_ids: &[i32],
        pixel_region: Option<&[i16]>,
    ) -> (Vec<f32>, i32) {
        let n = pixel_ids.len().min(mask.len());
        let cls = &table.classification;
        let none = u32::MAX;
        let ci: Vec<u32> = pixel_ids[..n]
            .iter()
            .map(|id| cls.index_of_id(*id).map_or(none, |i| i as u32))
            .collect();
        let mut vals = Vec::new();
        for p in 0..table.params.names.len() {
            let base = &table.params.values[p];
            let pv: Vec<f32> = (0..n)
                .map(|k| {
                    let c = ci[k];
                    if c == none {
                        return NO_DATA;
                    }
                    let c = c as usize;
                    if let Some(regions) = pixel_region {
                        let r = regions[k];
                        if r >= 0
                            && let Some(Some(v)) =
                                table.regions.get(r as usize).map(|(_, vals)| vals[p][c])
                        {
                            return v;
                        }
                    }
                    base[c]
                })
                .collect();
            vals.push(masked_mean(&mask[..n], &pv));
        }
        let mut counts = Vec::new();
        let best = masked_mode(&mask[..n], &ci, cls.len(), cls.nodata_index(), &mut counts);
        (vals, cls.ids.get(best).copied().unwrap_or(0))
    }
    #[test]
    fn fused_kernel_matches_separate_passes_bitwise() {
        let cls = Classification::new([
            (0, "NoData".to_string()),
            (11, "A".into()),
            (21, "B".into()),
            (41, "C".into()),
        ]);
        let table = FamilyTable {
            classification: cls,
            params: ParameterTable {
                names: vec!["n".into()],
                values: vec![vec![f32::NAN, 0.035, 0.1, 0.07]],
            },
            regions: vec![(
                RegionPolygon::default(),
                vec![vec![None, Some(0.05), None, Some(0.2)]],
            )],
        };
        let mut seed = 12345u64;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut sc = CompositeScratch::default();
        let mut out = CellComposite::default();
        for _ in 0..2000 {
            let n = (rnd() % 300) as usize + 1;
            // Runs of repeated classes and regions, as on a real sub-grid.
            let (mut ids, mut reg) = (Vec::new(), Vec::new());
            while ids.len() < n {
                let run = (rnd() % 40) as usize + 1;
                let id = [0, 11, 21, 41, 99][(rnd() % 5) as usize];
                let r = if rnd() % 2 == 0 { 0 } else { -1 };
                for _ in 0..run {
                    ids.push(id);
                    reg.push(r);
                }
            }
            ids.truncate(n);
            reg.truncate(n);
            let mask: Vec<bool> = ids.iter().map(|&id| rnd() % 5 != 0 && id != 99).collect();
            let regions = if rnd() % 2 == 0 {
                Some(reg.as_slice())
            } else {
                None
            };
            composite_cell(&table, &mask, &ids, regions, &mut sc, &mut out).unwrap();
            let (v, c) = old(&table, &mask, &ids, regions);
            assert_eq!(
                v.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                out.values.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                "{ids:?} {mask:?} {regions:?}"
            );
            assert_eq!(c, out.class_id);
        }
    }

    #[test]
    fn composite_lc_higher_priority_region_without_class_value_does_not_mask_lower_region() {
        let cls = Classification::new([(0, "NoData".into()), (1, "Grass".into())]);
        let sq = RegionPolygon::new(vec![vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 0.0],
        ]]);
        let table = FamilyTable {
            classification: cls,
            params: ParameterTable {
                names: vec!["ManningsN".into()],
                values: vec![vec![f32::NAN, 0.040]],
            },
            regions: vec![
                // Region 0 (higher priority) has no override for Grass.
                (sq.clone(), vec![vec![None, None]]),
                // Region 1 (lower priority) supplies 0.055 for Grass.
                (sq.clone(), vec![vec![None, Some(0.055)]]),
            ],
        };
        let grid = RasterGrid {
            rows: 2,
            cols: 2,
            min_x: 0.0,
            max_x: 10.0,
            min_y: 0.0,
            max_y: 10.0,
            cell_size: 5.0,
        };
        let polys = vec![
            RasterPolygon::from_region(&sq),
            RasterPolygon::from_region(&sq),
        ];
        let ids = [1, 1, 1, 1];
        let mask = [true; 4];
        let mut regions = vec![-1i16; 4];
        let mut paint = PaintScratch::default();
        paint_polygons_if(
            &grid,
            &polys,
            |k| k as i16,
            |k, px| table.has_region_value(k, 0, ids[px]),
            &mut regions,
            &mut paint,
        );
        let mut sc = CompositeScratch::default();
        let mut out = CellComposite::default();
        composite_cell(&table, &mask, &ids, Some(&regions), &mut sc, &mut out).unwrap();
        assert_eq!(out.values, vec![0.055]);
    }
}

#[cfg(test)]
mod composite_boundary_tests {
    use super::*;

    #[test]
    fn composite_cell_rejects_only_masked_unlisted_non_nodata_ids() {
        let table = FamilyTable {
            classification: Classification::new([(1, "Grass".into())]),
            params: ParameterTable {
                names: vec!["ManningsN".into()],
                values: vec![vec![0.05]],
            },
            regions: vec![],
        };
        let mut scratch = CompositeScratch::default();
        let mut out = CellComposite::default();
        let ids = [7, 1, 0];

        assert_eq!(
            composite_cell(&table, &[true; 3], &ids, None, &mut scratch, &mut out),
            Err(7)
        );
        composite_cell(
            &table,
            &[false, true, true],
            &ids,
            None,
            &mut scratch,
            &mut out,
        )
        .unwrap();
        assert_eq!(out.class_id, 1);
        assert_eq!(out.values, [0.05]);
    }

    #[test]
    fn composite_mean_filters_missing_values_and_keeps_finite_nonpositive_values() {
        let cls = Classification::new([(1, "Woods".into())]);
        let mut scratch = CompositeScratch::default();
        let mut out = CellComposite::default();
        for (value, expected) in [
            (0., Some(0.)),
            (-0., Some(0.)),
            (-0.05, Some(-0.05)),
            (NO_DATA, None),
            (f32::NAN, None),
            (f32::MAX, None),
        ] {
            let table = FamilyTable {
                classification: cls.clone(),
                params: ParameterTable {
                    names: vec!["ManningsN".into()],
                    values: vec![vec![value]],
                },
                regions: vec![],
            };
            composite_cell(&table, &[true; 2], &[1, 1], None, &mut scratch, &mut out).unwrap();
            assert_eq!(
                is_valid_value(out.values[0]).then_some(out.values[0].to_bits()),
                expected.map(f32::to_bits)
            );
            composite_cell(&table, &[true; 2], &[0, 0], None, &mut scratch, &mut out).unwrap();
            assert!(out.values[0].is_nan());
        }
    }
}

#[cfg(test)]
mod region_paint_boundary_tests {
    use super::*;

    #[test]
    fn composite_regions_use_eligible_storage_priority_independently_of_point_walk() {
        let polygon =
            RegionPolygon::native(&[vec![[0., 0.], [10., 0.], [10., 10.], [0., 10.], [0., 0.]]]);
        let grid = RasterGrid::new(2, 2, 10., 0., 10., 0.);
        let rings = vec![RasterPolygon::from_region(&polygon); 2];
        let ids = [1; 4];
        let mut paint = PaintScratch::default();
        let mut scratch = CompositeScratch::default();
        let mut output = CellComposite::default();
        let cls = Classification::new([(1, "Woods".into())]);
        for (high, low, expected) in [
            (0., 0.06, 0.06),
            (-0., 0.06, 0.06),
            (NO_DATA, 0.06, 0.06),
            (f32::NAN, 0.06, 0.06),
            (f32::MAX, 0.06, 0.06),
            (0.08, 0.06, 0.08),
            (0.06, 0.08, 0.06),
        ] {
            let table = ManningsTable::new_single_n(
                cls.clone(),
                vec![0.04],
                &[true],
                &[("Woods".into(), 0.04, vec![high, low])],
                vec![polygon.clone(), polygon.clone()],
                vec![f32::NAN; 2],
            );
            let family = FamilyTable::from_mannings(&table);
            let before = family.point_value(0, 1, 5., 5.);
            for point in [[-1., -1.], [1., 1.], [5., 5.], [2., 2.]] {
                let _ = family.point_value(0, 1, point[0], point[1]);
            }
            let mut regions = [-1; 4];
            paint_polygons_if(
                &grid,
                &rings,
                |i| i as i16,
                |i, pixel| family.has_region_value(i, 0, ids[pixel]),
                &mut regions,
                &mut paint,
            );
            composite_cell(
                &family,
                &[true; 4],
                &ids,
                Some(&regions),
                &mut scratch,
                &mut output,
            )
            .unwrap();
            assert_eq!(before, expected);
            assert_eq!(output.values, [expected]);
        }
    }
}
