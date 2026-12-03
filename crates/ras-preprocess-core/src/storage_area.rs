//! Storage-area curve integration for samples already selected by the terrain
//! query and polygon mask. Each point stores (volume, elevation).
//!
//! The geometry preprocessor still refuses storage-area models until the
//! raster query, storage metadata and solver topology have been qualified.

use crate::cell_volume::{NODATA, filter_keep};
use crate::histogram::Histogram;
use crate::profile::Point;

const HISTOGRAM_BINS: usize = 65_536;
const CURVE_TOLERANCE: f32 = 0.01;

/// Storage curve volume units.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VolumeUnits {
    AcreFeet,
    ThousandCubicMetres,
}

impl VolumeUnits {
    fn divisor(self) -> f64 {
        match self {
            Self::AcreFeet => 43_560.0,
            Self::ThousandCubicMetres => 1_000.0,
        }
    }
}

/// Integrates masked samples in raster order. Included NoData pixels must
/// remain in the input because the last curve segment uses coverage area.
/// Returns an empty curve for invalid areas or terrain without usable samples.
pub fn curve_from_samples(
    samples: &[f32],
    pixel_area: f64,
    polygon_area: f64,
    units: VolumeUnits,
) -> Vec<Point> {
    let polygon_area = polygon_area.abs();
    if !polygon_area.is_finite()
        || polygon_area == 0.0
        || !pixel_area.is_finite()
        || pixel_area <= 0.0
    {
        return Vec::new();
    }

    let valid = || {
        samples
            .iter()
            .copied()
            .filter(|&z| z.is_finite() && z != NODATA)
    };
    let mut minimum = f32::MAX;
    let mut maximum = f32::MIN;
    let mut count = 0;
    for elevation in valid() {
        minimum = minimum.min(elevation);
        maximum = maximum.max(elevation);
        count += 1;
    }
    if count == 0 {
        return Vec::new();
    }

    let divisor = units.divisor();
    let mut curve = vec![Point::new(0.0, minimum)];
    if maximum > minimum {
        let mut hist = Histogram::new(HISTOGRAM_BINS);
        hist.reset(f64::from(minimum), f64::from(maximum));
        let mut previous = minimum;
        let mut run = 0;
        for elevation in valid() {
            if elevation != previous {
                hist.add_area(f64::from(previous), pixel_area * run as f64);
                previous = elevation;
                run = 0;
            }
            run += 1;
        }
        hist.add_area(f64::from(previous), pixel_area * run as f64);

        let mut cumulative = Vec::new();
        hist.cumulative_values(&mut cumulative);
        let area_ratio = (polygon_area / f64::from(cumulative[HISTOGRAM_BINS - 1].x)) as f32;
        for point in &mut cumulative {
            point.x *= area_ratio;
        }

        let mut volume = 0.0f32;
        curve.extend(cumulative.windows(2).map(|pair| {
            let mean_area = (0.5 * f64::from(pair[0].x + pair[1].x)) as f32;
            volume += (pair[1].y - pair[0].y) * mean_area;
            Point::new((f64::from(volume) / divisor) as f32, pair[1].y)
        }));
        let mut keep = Vec::new();
        filter_keep(&curve, CURVE_TOLERANCE, &mut keep);
        curve = keep.into_iter().map(|i| curve[i]).collect();
    }

    let terminal_area = if count == samples.len() {
        polygon_area
    } else {
        count as f64 * pixel_area
    };
    let last = curve[curve.len() - 1];
    curve.push(Point::new(
        (f64::from(last.x) + terminal_area / divisor) as f32,
        last.y + 1.0,
    ));
    curve
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flat_storage_uses_polygon_area_only_with_full_terrain_coverage() {
        for (samples, terminal_volume) in [(&[120.0, 120.0][..], 2.0), (&[120.0, NODATA][..], 0.5)]
        {
            let curve = curve_from_samples(samples, 21_780.0, 87_120.0, VolumeUnits::AcreFeet);
            assert_eq!(curve.len(), 2);
            assert_eq!((curve[0].x, curve[0].y), (0.0, 120.0));
            assert_eq!((curve[1].x, curve[1].y), (terminal_volume, 121.0));
        }
    }

    #[test]
    fn nonflat_storage_integrates_bin_edges_before_extending_the_curve() {
        let curve = curve_from_samples(
            &[0.0, 1.0],
            1_000.0,
            2_000.0,
            VolumeUnits::ThousandCubicMetres,
        );
        let terminal_elevation = 65_535.0 / 65_536.0;
        let terminal_volume = 1.0 - 0.5 / 65_536.0;
        assert_eq!(curve.len(), 3);
        assert_eq!(
            (curve[1].x, curve[1].y),
            (terminal_volume, terminal_elevation)
        );
        assert_eq!(
            (curve[2].x, curve[2].y),
            (terminal_volume + 2.0, terminal_elevation + 1.0)
        );
    }

    #[test]
    fn empty_terrain_yields_no_curve() {
        assert!(curve_from_samples(&[NODATA], 1.0, 1.0, VolumeUnits::AcreFeet).is_empty());
    }
}
