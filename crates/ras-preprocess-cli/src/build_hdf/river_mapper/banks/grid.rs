use std::collections::BTreeSet;

use anyhow::{Result, ensure};
use ras_commander_fast_preprocess_core::polygon_raster::RasterGrid;

use super::{XY, delta, lerp};

type Segment = (usize, usize);

/// Visits bank segments in the order their cells are reached along the cut.
/// The first of two near-coincident intersections at a shared bank vertex
/// determines the interpolated point used to start the edge offset.
pub(super) struct BankGrid {
    grid: RasterGrid,
    cells: Vec<Vec<Segment>>,
}

impl BankGrid {
    pub(super) fn new(lines: &[Vec<XY>; 2]) -> Result<Self> {
        let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for point in lines.iter().flatten() {
            for i in 0..2 {
                low[i] = low[i].min(point[i]);
                high[i] = high[i].max(point[i]);
            }
        }
        let segments = lines.iter().map(|line| line.len() - 1).sum::<usize>();
        let cells = (segments as f64 / 32.0)
            .round_ties_even()
            .clamp(1.0, 4096.0) as i32;
        let mut grid = RasterGrid::fit(cells, high[0], low[0], high[1], low[1]);
        // Cell crossings use the spacing implied by the rounded X bounds.
        grid.cell_size = (grid.max_x - grid.min_x) / f64::from(grid.cols);
        ensure!(
            grid.cell_size.is_finite() && grid.cell_size > 0.0,
            "invalid bank intersection grid"
        );
        let mut cells = vec![Vec::new(); grid.cell_count()];
        for (bank, line) in lines.iter().enumerate() {
            for (segment, pair) in line.windows(2).enumerate() {
                for bin in walk(&grid, pair[0], pair[1]) {
                    cells[bin].push((bank, segment));
                }
            }
        }
        Ok(Self { grid, cells })
    }

    pub(super) fn candidates(&self, cut: &[XY]) -> Vec<Segment> {
        let mut seen = BTreeSet::new();
        walk(&self.grid, cut[0], cut[1])
            .into_iter()
            .flat_map(|i| self.cells[i].iter().copied())
            .filter(|&segment| seen.insert(segment))
            .collect()
    }
}

fn walk(grid: &RasterGrid, a: XY, b: XY) -> Vec<usize> {
    let [dx, dy] = delta(b, a);
    let (mut enter, mut leave) = (0.0_f64, 1.0_f64);
    for (origin, change, low, high) in [
        (a[0], dx, grid.min_x, grid.max_x),
        (a[1], dy, grid.min_y, grid.max_y),
    ] {
        if change == 0.0 {
            if origin < low || origin > high {
                return Vec::new();
            }
            continue;
        }
        let t = (low - origin) / change;
        let u = (high - origin) / change;
        enter = enter.max(t.min(u));
        leave = leave.min(t.max(u));
        if enter > leave {
            return Vec::new();
        }
    }
    let start = if enter > 0.0 { lerp(a, b, enter) } else { a };
    let end = if leave < 1.0 { lerp(a, b, leave) } else { b };
    let [dx, dy] = delta(end, start);
    let at = |[x, y]: XY| {
        (
            grid.row(y).clamp(0, grid.rows - 1),
            grid.col(x).clamp(0, grid.cols - 1),
        )
    };
    let (mut row, mut col) = at(start);
    let (end_row, end_col) = at(end);
    let index = |row, col| grid.cell_index(row, col) as usize;
    let mut cells = vec![index(row, col)];
    while (row, col) != (end_row, end_col) {
        let x = if col == end_col {
            f64::INFINITY
        } else {
            (grid.cell_min_x(col + i32::from(col < end_col)) - start[0]) / dx
        };
        let y = if row == end_row {
            f64::INFINITY
        } else {
            (grid.cell_max_y(row + i32::from(row < end_row)) - start[1]) / dy
        };
        if col == end_col || (row != end_row && y < x) {
            row += if row < end_row { 1 } else { -1 };
        } else {
            col += if col < end_col { 1 } else { -1 };
        }
        cells.push(index(row, col));
    }
    cells
}

#[test]
fn outgoing_segment_is_encountered_first_across_a_grid_boundary() {
    let grid = RasterGrid::new(2, 4, 40.0, 0.0, 20.0, 0.0);
    let vertex = [31.0, 5.0];

    // The cut reaches column 2 first. Only the outgoing segment is
    // indexed there, even though both segments contain the crossing.
    let cut = walk(&grid, [24.0, 1.5], [34.0, 6.5]);
    let incoming = walk(&grid, [36.0, 2.0], vertex);
    let outgoing = walk(&grid, vertex, [23.0, 8.0]);
    let west = grid.cell_index(1, 2) as usize;
    let east = grid.cell_index(1, 3) as usize;
    assert_eq!(cut, [west, east]);
    assert_eq!(incoming, [east]);
    assert_eq!(outgoing, [east, west]);
}
