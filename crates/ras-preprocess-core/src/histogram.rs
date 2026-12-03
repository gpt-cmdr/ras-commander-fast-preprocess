//! The fixed-bin area histogram native Stage 4 accumulates terrain pixels into.
//!
//! Bins are binary64 areas over `[minimum, maximum]`; a value's bin is the native
//! `Math.Round` (round half to even) of its offset from the first bin centre, clamped to the
//! first/last bin at and beyond the limits.

use crate::profile::Point;

/// The bin count HEC-RAS 7.0.1 uses for cell elevation–area curves.
pub const CELL_HISTOGRAM_BINS: usize = 256;

#[derive(Clone, Debug)]
pub struct Histogram {
    minimum: f64,
    maximum: f64,
    increment: f64,
    inv_increment: f64,
    min_offset: f64,
    bins: Vec<f64>,
    /// Values whose rounded bin fell outside the bins (native would fault); clamped here.
    out_of_range: u64,
}

impl Histogram {
    pub fn new(bin_count: usize) -> Self {
        Self {
            minimum: 0.0,
            maximum: 0.0,
            increment: 0.0,
            inv_increment: 0.0,
            min_offset: 0.0,
            bins: vec![0.0; bin_count],
            out_of_range: 0,
        }
    }

    /// Clear the bins and set new limits.
    pub fn reset(&mut self, minimum: f64, maximum: f64) {
        self.minimum = minimum;
        self.maximum = maximum;
        self.bins.fill(0.0);
        self.increment = (maximum - minimum) / self.bins.len() as f64;
        self.inv_increment = 1.0 / self.increment;
        self.min_offset = minimum + self.increment * 0.5;
        self.out_of_range = 0;
    }

    #[inline]
    pub fn bin_index(&mut self, value: f64) -> usize {
        if value <= self.minimum {
            return 0;
        }
        let last = self.bins.len() - 1;
        if value >= self.maximum {
            return last;
        }
        let i = ((value - self.min_offset) * self.inv_increment).round_ties_even();
        if i < 0.0 {
            self.out_of_range += 1;
            0
        } else if i > last as f64 {
            self.out_of_range += 1;
            last
        } else {
            i as usize
        }
    }

    #[inline]
    pub fn add_area(&mut self, value: f64, area: f64) {
        let i = self.bin_index(value);
        self.bins[i] += area;
    }

    #[inline]
    pub fn bin_minimum(&self, index: usize) -> f64 {
        self.minimum + self.increment * index as f64
    }

    /// Cumulative area at each bin's lower edge: `(area, elevation)` rounded to binary32.
    pub fn cumulative_values(&self, out: &mut Vec<Point>) {
        out.clear();
        let mut sum = 0.0f64;
        for (i, b) in self.bins.iter().enumerate() {
            sum += *b;
            out.push(Point::new(sum as f32, self.bin_minimum(i) as f32));
        }
    }

    pub fn out_of_range(&self) -> u64 {
        self.out_of_range
    }

    pub fn bins(&self) -> &[f64] {
        &self.bins
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins_clamp_and_round_half_even() {
        let mut h = Histogram::new(4);
        h.reset(0.0, 4.0);
        assert_eq!(h.bin_index(-1.0), 0);
        assert_eq!(h.bin_index(4.0), 3);
        // Bin centre offset 0.5: value 1.0 -> (1.0 - 0.5) = 0.5 -> rounds to 0 (half to even).
        assert_eq!(h.bin_index(1.0), 0);
        assert_eq!(h.bin_index(2.0), 2);
        assert_eq!(h.bin_index(1.2), 1);
    }

    #[test]
    fn cumulative_is_running_sum() {
        let mut h = Histogram::new(4);
        h.reset(0.0, 4.0);
        h.add_area(0.2, 1.0);
        h.add_area(3.9, 2.0);
        let mut pts = Vec::new();
        h.cumulative_values(&mut pts);
        let xs: Vec<f32> = pts.iter().map(|p| p.x).collect();
        assert_eq!(xs, vec![1.0, 1.0, 1.0, 3.0]);
        assert_eq!(pts[3].y, 3.0);
    }
}
