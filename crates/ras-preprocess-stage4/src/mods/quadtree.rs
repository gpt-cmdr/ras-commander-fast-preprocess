//! The control-point layer's quadtree and its
//! rectangle query order, which decides which control point wins when several snap to the same
//! ground-line station.
//!
//! - Root grid: about 1024 square bins over the points' bounding box (row 0 at the bottom).
//!   Only occupied bins are stored, keyed by row then column, so a layer of tiny extent (whose
//!   first resize can add billions of bins) costs no memory and traversal stays row-major.
//! - Insertion in feature-ID order. A point within 1e-4 of the grid's max edge (in practice the
//!   extreme point of the limiting axis) grows the grid, rebuilds the root and re-inserts every
//!   earlier point in traversal order, then the triggering point. Beyond 2^52, rounding can
//!   keep the max edge in place; the tree is then stalled: the point joins its edge bin and
//!   queries box-filter every item in traversal order.
//! - Leaves split above 100 items when the spread (population SD, either axis) exceeds
//!   min(1 % of the side, 0.1); children are upper-left, upper-right, lower-left, lower-right.
//!   A split that could never separate the items is skipped and stalls the tree too.
//! - The query returns the items of fully covered leaves first, then the box-filtered items of
//!   partly covered leaves, each in traversal order and leaf insertion order.
//!
//! The sparse root grid and both guards come from ras-commander-fast-map
//! (`src/cp_quadtree.rs`, MIT), whose quadtree was ported from this file.

use std::collections::BTreeMap;

const NUM_BINS: f64 = 1024.0;
const BIN_SIZE: usize = 100;

#[derive(Clone, Debug)]
struct Stats {
    n: f64,
    sx: f64,
    sxx: f64,
    sy: f64,
    syy: f64,
}

impl Stats {
    fn new() -> Self {
        Stats {
            n: 0.0,
            sx: 0.0,
            sxx: 0.0,
            sy: 0.0,
            syy: 0.0,
        }
    }
    fn add(&mut self, x: f64, y: f64) {
        self.n += 1.0;
        self.sx += x;
        self.sxx += x * x;
        self.sy += y;
        self.syy += y * y;
    }
    fn sd(s: f64, ss: f64, n: f64) -> f64 {
        let m = s / n;
        let v = ss / n - m * m;
        if v > 0.0 { v.sqrt() } else { 0.0 }
    }
}

#[derive(Clone, Debug)]
enum Node {
    Leaf { items: Vec<u32>, stats: Stats },
    Inner(Box<[Node; 4]>),
}

#[derive(Clone, Debug)]
struct Bounds {
    x0: f64,
    y0: f64,
    side: f64,
}

impl Bounds {
    fn child(&self, q: usize) -> Bounds {
        let h = self.side * 0.5;
        match q {
            0 => Bounds {
                x0: self.x0,
                y0: self.y0 + h,
                side: h,
            },
            1 => Bounds {
                x0: self.x0 + h,
                y0: self.y0 + h,
                side: h,
            },
            2 => Bounds {
                x0: self.x0,
                y0: self.y0,
                side: h,
            },
            _ => Bounds {
                x0: self.x0 + h,
                y0: self.y0,
                side: h,
            },
        }
    }
    fn quadrant(&self, x: f64, y: f64) -> usize {
        let (cx, cy) = (self.x0 + self.side * 0.5, self.y0 + self.side * 0.5);
        let upper = y >= cy;
        match (upper, x < cx) {
            (true, true) => 0,
            (true, false) => 1,
            (false, true) => 2,
            (false, false) => 3,
        }
    }
}

fn leaf() -> Node {
    Node::Leaf {
        items: Vec::new(),
        stats: Stats::new(),
    }
}

/// Insert `id` below `node`; true when that skipped an endless split.
fn insert(node: &mut Node, b: &Bounds, pts: &[[f64; 2]], id: u32) -> bool {
    match node {
        Node::Inner(ch) => {
            let q = b.quadrant(pts[id as usize][0], pts[id as usize][1]);
            insert(&mut ch[q], &b.child(q), pts, id)
        }
        Node::Leaf { items, stats } => {
            let p = pts[id as usize];
            stats.add(p[0] - b.x0, p[1] - b.y0);
            let lim = (0.01 * b.side).min(0.1);
            let split = items.len() + 1 > BIN_SIZE
                && (Stats::sd(stats.sx, stats.sxx, stats.n) > lim
                    || Stats::sd(stats.sy, stats.syy, stats.n) > lim);
            // Endless when the children keep this corner and one of them gets every item: it then
            // has the same offsets and spread, and a smaller limit, at every further level.
            let (q, c) = (b.quadrant(p[0], p[1]), b.child(1));
            let endless = split
                && (c.x0, c.y0) == (b.x0, b.y0)
                && items.iter().all(|&i| {
                    let p = pts[i as usize];
                    b.quadrant(p[0], p[1]) == q
                });
            if split && !endless {
                let old = std::mem::take(items);
                *node = Node::Inner(Box::new([leaf(), leaf(), leaf(), leaf()]));
                let mut stalled = false;
                for i in old {
                    stalled |= insert(node, b, pts, i);
                }
                insert(node, b, pts, id) || stalled
            } else {
                items.push(id);
                endless
            }
        }
    }
}

fn traverse(node: &Node, out: &mut Vec<u32>) {
    match node {
        Node::Leaf { items, .. } => out.extend_from_slice(items),
        Node::Inner(ch) => ch.iter().for_each(|c| traverse(c, out)),
    }
}

/// The control-point quadtree.
#[derive(Clone, Debug)]
pub struct QuadTree {
    pts: Vec<[f64; 2]>,
    min_x: f64,
    min_y: f64,
    /// Absolute grid corners: sizes are `max - min`, so their rounding decides edge points.
    max_x: f64,
    max_y: f64,
    rows: usize,
    cols: usize,
    side: f64,
    /// Occupied root bins by (row, column).
    bins: BTreeMap<(usize, usize), Node>,
    /// Rounding stopped a resize or a split: items may lie outside their bins.
    stalled: bool,
}

impl QuadTree {
    /// Build over `pts` (feature-ID order), the layer's extent being their bounding box.
    pub fn new(pts: Vec<[f64; 2]>) -> Self {
        let (mut x0, mut x1, mut y0, mut y1) = (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        );
        for p in &pts {
            x0 = x0.min(p[0]);
            x1 = x1.max(p[0]);
            y0 = y0.min(p[1]);
            y1 = y1.max(p[1]);
        }
        if pts.is_empty() {
            (x0, x1, y0, y1) = (0.0, 1.0, 0.0, 1.0);
        }
        // A degenerate axis is padded by 1 % on both sides.
        if x1 - x0 == 0.0 {
            let d = (x0.abs() * 0.01).max(0.01);
            (x0, x1) = (x0 - d, x1 + d);
        }
        if y1 - y0 == 0.0 {
            let d = (y0.abs() * 0.01).max(0.01);
            (y0, y1) = (y0 - d, y1 + d);
        }
        let (dx, dy) = (x1 - x0, y1 - y0);
        let a = dx / dy;
        let s = (NUM_BINS / a).sqrt();
        let (mut rows, mut cols) = (s.floor() as usize, (s * a).floor() as usize);
        if rows == 0 {
            (rows, cols) = (1, NUM_BINS as usize);
        } else if cols == 0 {
            (rows, cols) = (NUM_BINS as usize, 1);
        }
        let side = (dx / cols as f64).max(dy / rows as f64);
        let mut t = QuadTree {
            pts,
            min_x: x0,
            min_y: y0,
            max_x: x0 + cols as f64 * side,
            max_y: y0 + rows as f64 * side,
            rows,
            cols,
            side,
            bins: BTreeMap::new(),
            stalled: false,
        };
        for id in 0..t.pts.len() as u32 {
            t.insert(id);
        }
        t
    }

    fn size_x(&self) -> f64 {
        self.max_x - self.min_x
    }

    fn size_y(&self) -> f64 {
        self.max_y - self.min_y
    }

    fn bounds(&self, r: usize, c: usize) -> Bounds {
        Bounds {
            x0: self.min_x + c as f64 * self.side,
            y0: self.min_y + r as f64 * self.side,
            side: self.side,
        }
    }

    fn order(&self) -> Vec<u32> {
        let mut out = Vec::new();
        for n in self.bins.values() {
            traverse(n, &mut out);
        }
        out
    }

    /// Bins added past the max edge: `ceil(1 / side)`, plus one when it divides exactly (the
    /// overshoot is the hard-coded 1.0 for a point within 1e-4 of the edge).
    fn grow(&self) -> usize {
        let k = (1.0 / self.side).ceil() as usize;
        if 1.0 % self.side == 0.0 {
            k.saturating_add(1)
        } else {
            k.max(1)
        }
    }

    fn insert(&mut self, id: u32) {
        let p = self.pts[id as usize];
        let (dx, dy) = (p[0] - self.min_x, p[1] - self.min_y);
        let gx = dx < 0.0 || dx >= self.size_x() - 1e-4;
        let gy = dy < 0.0 || dy >= self.size_y() - 1e-4;
        if gx || gy {
            let k = self.grow();
            let step = k as f64 * self.side;
            // Never true below 2^52 on a grid the former dense storage could hold: there k does
            // not saturate, so the step is at least 1 (to rounding) and at least the side, and
            // half an ulp of the edge is smaller.
            if (gx && self.max_x + step <= self.max_x) || (gy && self.max_y + step <= self.max_y) {
                self.stalled = true;
                self.insert_in_bin(id, dx, dy);
                return;
            }
            let order = self.order();
            if gx {
                self.cols = self.cols.saturating_add(k);
                self.max_x += step;
            }
            if gy {
                self.rows = self.rows.saturating_add(k);
                self.max_y += step;
            }
            let (sx, sy) = (self.size_x(), self.size_y());
            self.side = if self.cols < self.rows {
                sy / self.rows as f64
            } else {
                sx / self.cols as f64
            };
            self.bins.clear();
            for i in order {
                self.insert(i);
            }
            self.insert(id);
            return;
        }
        self.insert_in_bin(id, dx, dy);
    }

    /// Insert into the root bin at offset `(dx, dy)`, clamped to the grid.
    fn insert_in_bin(&mut self, id: u32, dx: f64, dy: f64) {
        let r = ((dy / self.side).floor() as usize).min(self.rows - 1);
        let c = ((dx / self.side).floor() as usize).min(self.cols - 1);
        let b = self.bounds(r, c);
        let pts = std::mem::take(&mut self.pts);
        if insert(self.bins.entry((r, c)).or_insert_with(leaf), &b, &pts, id) {
            self.stalled = true;
        }
        self.pts = pts;
    }

    /// Feature indices in the box `[x0, x1] x [y0, y1]`, in native query order.
    pub fn query(&self, x0: f64, x1: f64, y0: f64, y1: f64) -> Vec<u32> {
        let inside = |i: &u32| {
            let p = self.pts[*i as usize];
            p[0] >= x0 && p[0] <= x1 && p[1] >= y0 && p[1] <= y1
        };
        if self.stalled {
            let mut all = self.order();
            all.retain(inside);
            return all;
        }
        let (mut full, mut part) = (Vec::new(), Vec::new());
        fn walk(n: &Node, b: &Bounds, q: [f64; 4], full: &mut Vec<u32>, part: &mut Vec<u32>) {
            let (bx1, by1) = (b.x0 + b.side, b.y0 + b.side);
            if bx1 < q[0] || b.x0 > q[1] || by1 < q[2] || b.y0 > q[3] {
                return;
            }
            match n {
                Node::Inner(ch) => {
                    for (k, c) in ch.iter().enumerate() {
                        walk(c, &b.child(k), q, full, part);
                    }
                }
                Node::Leaf { items, .. } => {
                    if b.x0 >= q[0] && bx1 <= q[1] && b.y0 >= q[2] && by1 <= q[3] {
                        full.extend_from_slice(items);
                    } else {
                        part.extend_from_slice(items);
                    }
                }
            }
        }
        let q = [x0, x1, y0, y1];
        for (&(r, c), n) in &self.bins {
            walk(n, &self.bounds(r, c), q, &mut full, &mut part);
        }
        // Fully covered leaves first (over all bins), then the box-filtered partly covered
        // ones. Splitting per root bin instead fails p_cpend_t feature 9 (workstream R).
        part.retain(inside);
        full.extend(part);
        full
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn query_returns_every_point_in_the_box_once() {
        let pts: Vec<[f64; 2]> = (0..2000)
            .map(|i| [(i * 37 % 1000) as f64, (i * 91 % 700) as f64 * 0.5])
            .collect();
        let t = QuadTree::new(pts.clone());
        let mut q = t.query(100.0, 400.0, 50.0, 200.0);
        q.sort();
        let want: Vec<u32> = (0..pts.len() as u32)
            .filter(|&i| {
                let p = pts[i as usize];
                p[0] >= 100.0 && p[0] <= 400.0 && p[1] >= 50.0 && p[1] <= 200.0
            })
            .collect();
        assert_eq!(q, want);
    }

    #[test]
    fn extreme_point_resize_reinserts_in_traversal_order() {
        // 32 x 32 bins of side 0.0325: point 1 lies one column before point 0. Point 3, the
        // max corner, grows the grid to 63 x 63 bins of a slightly larger side, which puts
        // both in column 0: replayed in traversal order, 1 stays ahead of 0. Replaying by
        // feature ID would give [0, 1, 2, 3].
        let t = QuadTree::new(vec![
            [0.0325, 0.0],
            [0.026000000000000002, 0.0],
            [0.0, 0.0],
            [1.04, 1.04],
        ]);
        assert_eq!(t.query(-1.0, 2.0, -1.0, 2.0), vec![1, 2, 0, 3]);
    }

    #[test]
    fn resize_replays_a_split_leaf_child_by_child() {
        // Points 0 to 100 share a bin and split it: point 100 lands in an earlier child than
        // point 0. Point 101 grows the grid, which replays the leaf's children in order.
        let mut pts = vec![[0.01625, 0.0]];
        pts.extend([[0.03, 0.0]; 99]);
        pts.extend([[0.0, 0.0], [1.04, 1.04]]);
        let order = QuadTree::new(pts).query(-1.0, 2.0, -1.0, 2.0);
        assert_eq!(order[..4], [100, 0, 1, 2]);
    }

    #[test]
    fn fully_covered_leaves_come_before_partly_covered_ones() {
        // 32 x 32 bins of side 0.625 over (0, 0)-(20, 20). The box cuts the bin of point 0
        // ([0.625, 1.25]) and covers those of points 1 and 3; point 2 lies outside it.
        let pts = vec![[1.0, 1.0], [15.0, 15.0], [0.0, 0.0], [20.0, 20.0]];
        let t = QuadTree::new(pts);
        assert_eq!(t.query(0.9, 25.0, 0.9, 25.0), vec![1, 3, 0]);
    }

    /// A seeded layer (splitmix64). The shapes are the ones that decide the order: scattered
    /// points, clusters (leaf splits), duplicates, points on bin edges and points on or within
    /// 1e-4 of the max edge (resizes), and a degenerate axis.
    fn seeded_layer(seed: u64) -> Vec<[f64; 2]> {
        let mut state = seed;
        let mut rng = move || {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        };
        let n = [1, 2, 3, 7, 40, 150, 400, 900][(rng() * 8.0) as usize];
        let extent = [0.5, 1.0, 32.0, 100.0, 5280.0, 250_000.0];
        let w = extent[(rng() * 6.0) as usize];
        let h = extent[(rng() * 6.0) as usize];
        let origin = [[0.0, 0.0], [-50.0, 7.25], [3_100_000.125, 13_800_000.5]];
        let o = origin[(rng() * 3.0) as usize];
        let mut pts: Vec<[f64; 2]> = Vec::new();
        for i in 0..n {
            let (u, v) = (rng(), rng());
            let [x, y] = match (seed % 6, i % 4) {
                (1, 1..) => [0.25 + u * 0.01, 0.75 + v * 0.01],
                (2, 1..) => {
                    pts.push(pts[(u * pts.len() as f64) as usize]);
                    continue;
                }
                (3, _) => [(u * 33.0).floor() / 32.0, (v * 33.0).floor() / 32.0],
                (4, 0) => [1.0, v],
                (4, 1) => [u, 1.0 - 5e-5 / h],
                (5, _) => [0.5, v],
                _ => [u, v],
            };
            pts.push([o[0] + x * w, o[1] + y * h]);
        }
        pts
    }

    #[test]
    fn query_order_matches_the_dense_root_grid_on_seeded_layers() {
        // FNV-1a over the full query orders. The digest was recorded from the dense root grid
        // that the sparse one replaced, so any change of order on any layer changes it.
        let mut digest = 0xcbf2_9ce4_8422_2325_u64;
        for seed in 0..240 {
            let pts = seeded_layer(seed);
            let t = QuadTree::new(pts.clone());
            let (a, b) = (pts[0], pts[pts.len() / 2]);
            for q in [
                t.query(f64::MIN, f64::MAX, f64::MIN, f64::MAX),
                t.query(
                    a[0].min(b[0]),
                    a[0].max(b[0]),
                    a[1].min(b[1]),
                    a[1].max(b[1]),
                ),
                t.query(a[0] - 0.3, a[0] + 9.0, f64::MIN, b[1]),
            ] {
                for v in std::iter::once(q.len() as u32).chain(q) {
                    digest = (digest ^ u64::from(v)).wrapping_mul(0x0100_0000_01b3);
                }
            }
        }
        assert_eq!(digest, 0xfcc3_d93d_7c7d_861f, "{digest:#x}");
    }

    #[test]
    fn tiny_layer_extent_stores_only_occupied_root_bins() {
        // The max point grows both axes by ceil(1 / side) bins: 2.7 million root bins for two
        // points 0.02 apart, over a billion (about 70 GB stored densely) for 0.001 apart.
        for d in [0.02, 0.001] {
            let t = QuadTree::new(vec![[0.0, 0.0], [d, d]]);
            assert!(t.rows > 1000 && t.cols > 1000);
            assert_eq!(t.bins.len(), 2, "stored root bins, points {d} apart");
            assert_eq!(t.query(-1.0, 1.0, -1.0, 1.0), vec![0, 1]);
            assert_eq!(t.query(d / 2.0, 1.0, d / 2.0, 1.0), vec![1]);
        }
    }

    #[test]
    fn growth_count_saturates_on_a_tiny_power_of_two_extent() {
        // Side 2^-64: 1 / side saturates the cast and divides 1 exactly.
        let d = 2f64.powi(-59);
        let t = QuadTree::new(vec![[0.0, 0.0], [d, d]]);
        assert_eq!(t.query(-1.0, 1.0, -1.0, 1.0), vec![0, 1]);
        assert_eq!(t.query(d, 1.0, d, 1.0), vec![1]);
    }

    #[test]
    fn resize_never_stalls_below_2_pow_52() {
        // Sampled pairings of corners just inside +-2^52 (and smaller) with extents from one
        // ulp to the whole range, on both axes; each layer ends on both max edges.
        let top = 2f64.powi(52).next_down();
        let mut spans = Vec::new();
        for e in [0, 10, 23, 40, 50, 51, 52] {
            let hi = 2f64.powi(e).next_down().min(top);
            for lo in [hi.next_down(), -hi, 0.0]
                .into_iter()
                .chain((-52..=52).map(|d| hi - 2f64.powi(d)))
            {
                spans.extend([(lo, hi), (-hi, -lo)]);
            }
        }
        spans.retain(|&(lo, hi)| lo < hi && lo >= -top);
        let mut resized = 0;
        for (i, &(x0, x1)) in spans.iter().enumerate() {
            for &(y0, y1) in spans.iter().skip(i % 7).step_by(7) {
                let pts = vec![[x0, y0], [x1, y0], [x0, y1], [x1, y1]];
                let t = QuadTree::new(pts);
                assert!(!t.stalled, "x {x0} {x1}, y {y0} {y1}");
                resized += u32::from(t.rows > 1024 || t.cols > 1024);
            }
        }
        assert!(resized > 1000);
    }

    #[test]
    fn stalled_resize_still_answers_box_queries() {
        // At 2^56 a double steps by 16, so growing by one or two units never moves max_x.
        let x = 2f64.powi(56);
        let mut pts = vec![[x, 0.0], [x + 32.0, 32.0], [x + 16.0, 16.0]];
        pts.extend((0..200).map(|i| [x + 32.0, f64::from(i % 40)]));
        let t = QuadTree::new(pts.clone());
        assert!(t.stalled);
        for b in [
            [x - 64.0, x + 64.0, -1.0, 64.0],
            [x + 32.0, x + 32.0, 3.0, 9.0],
            [x, x + 16.0, 0.0, 16.0],
            [x + 48.0, x + 64.0, -1.0, 64.0],
        ] {
            let mut q = t.query(b[0], b[1], b[2], b[3]);
            q.sort();
            let want: Vec<u32> = (0..pts.len() as u32)
                .filter(|&i| {
                    let p = pts[i as usize];
                    p[0] >= b[0] && p[0] <= b[1] && p[1] >= b[2] && p[1] <= b[3]
                })
                .collect();
            assert_eq!(q, want);
        }
        // Here the rounded bounds of the edge bin exclude the point it holds: only the box
        // filter over every item finds it.
        let p = [-5.404319552844594e16, 58.14000472406931];
        let t = QuadTree::new(vec![[-5.404319552844595e16, 32.114306109598445], p]);
        assert!(t.stalled);
        assert_eq!(t.query(p[0], p[0], p[1], p[1]), vec![1]);
    }

    #[test]
    fn leaf_that_halving_cannot_divide_is_not_split() {
        // Bins of side 1. At x = 2^52 + 32 (steps of 1) the half side 0.5 rounds back to the
        // corner, and at y = 2^56 (steps of 16) nothing below 8 moves it. The stalled max-y
        // edge puts x = 31 and x = 32 in the last bin: a spread that splitting cannot reduce.
        let (x, y) = (2f64.powi(52) + 1.0, 2f64.powi(56));
        let mut pts = vec![[x, y]];
        pts.extend((0..200).map(|i| [x + 31.0 + f64::from(i % 2), y + 32.0]));
        let t = QuadTree::new(pts);
        assert!(t.stalled);
        let mut q = t.query(f64::MIN, f64::MAX, f64::MIN, f64::MAX);
        q.sort();
        assert_eq!(q, (0..201).collect::<Vec<u32>>());
    }
}
