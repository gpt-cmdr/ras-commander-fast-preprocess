//! Packed variable-length tables: an `Info` dataset of `[start, count]` rows indexing into a
//! `Values` dataset, as HEC-RAS stores per-face and per-cell curves.

use serde::Serialize;

use crate::error::{Error, Result};

/// A HEC-RAS packed table.
///
/// - `info[i] = [start, count]` (`int32`, columns `Starting Index`/`Start Index` and `Count`):
///   row `i` owns `values[start.. start + count]`. A `count` of 0 is an empty row; HEC-RAS then
///   usually stores `start = 0` (perimeter tables) or the running offset (curves).
/// - `values` rows have `N` columns of one element type (`f32` curves, `f64` coordinates,
///   `i32` index/orientation pairs).
#[derive(Debug, Clone, PartialEq)]
pub struct PackedTable<T, const N: usize> {
    /// Dataset path of the `Info` table.
    pub info_path: String,
    /// Dataset path of the `Values` table.
    pub values_path: String,
    pub info: Vec<[i32; 2]>,
    pub values: Vec<[T; N]>,
    /// `Column` attribute of the `Values` dataset.
    pub value_columns: Vec<String>,
    /// `Units` attribute of the `Values` dataset (empty when absent).
    pub value_units: Vec<String>,
}

/// Packing facts, for summaries and validation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct PackedStats {
    pub rows: usize,
    pub value_rows: usize,
    pub nonempty_rows: usize,
    pub max_count: usize,
    /// Every non-empty row starts where the previous non-empty row ended, from 0, and the last
    /// one ends at `value_rows` (the layout HEC-RAS writes for curves).
    pub dense_in_order: bool,
}

impl<T, const N: usize> PackedTable<T, N> {
    /// Number of `Info` rows.
    pub fn len(&self) -> usize {
        self.info.len()
    }

    pub fn is_empty(&self) -> bool {
        self.info.is_empty()
    }

    /// The value rows owned by `row`, or `None` past the end. Ranges are validated on read.
    pub fn row(&self, row: usize) -> Option<&[[T; N]]> {
        let [start, count] = *self.info.get(row)?;
        let start = usize::try_from(start).ok()?;
        let count = usize::try_from(count).ok()?;
        self.values.get(start..start.checked_add(count)?)
    }

    /// Check that every range is non-negative and inside `values`.
    pub fn validate(&self) -> Result<()> {
        let n = self.values.len();
        for (i, &[start, count]) in self.info.iter().enumerate() {
            let ok = start >= 0
                && count >= 0
                && (start as usize)
                    .checked_add(count as usize)
                    .is_some_and(|end| end <= n);
            if !ok {
                return Err(Error::invalid(
                    &self.info_path,
                    format!("row {i} range [{start}, {count}] exceeds {n} value rows"),
                ));
            }
        }
        Ok(())
    }

    pub fn stats(&self) -> PackedStats {
        let mut next = 0i64;
        let mut dense = true;
        let mut nonempty = 0;
        let mut max_count = 0usize;
        for &[start, count] in &self.info {
            if count > 0 {
                nonempty += 1;
                max_count = max_count.max(count as usize);
                if i64::from(start) != next {
                    dense = false;
                }
                next = i64::from(start) + i64::from(count);
            }
        }
        PackedStats {
            rows: self.info.len(),
            value_rows: self.values.len(),
            nonempty_rows: nonempty,
            max_count,
            dense_in_order: dense && next == self.values.len() as i64,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(info: Vec<[i32; 2]>, values: Vec<[f32; 2]>) -> PackedTable<f32, 2> {
        PackedTable {
            info_path: "Info".into(),
            values_path: "Values".into(),
            info,
            values,
            value_columns: vec![],
            value_units: vec![],
        }
    }

    #[test]
    fn rows_and_stats() {
        let t = table(
            vec![[0, 2], [0, 0], [2, 1]],
            vec![[0.0, 1.0], [1.0, 2.0], [5.0, 6.0]],
        );
        t.validate().unwrap();
        assert_eq!(t.row(0).unwrap().len(), 2);
        assert_eq!(t.row(1).unwrap().len(), 0);
        assert_eq!(t.row(2).unwrap(), &[[5.0, 6.0]]);
        let s = t.stats();
        assert_eq!(s.nonempty_rows, 2);
        assert!(s.dense_in_order);
    }

    #[test]
    fn out_of_range_is_refused() {
        let t = table(vec![[0, 3]], vec![[0.0, 1.0]]);
        assert!(t.validate().is_err());
    }
}
