//! Diagnostic (workstream M): list every per-tile Stage 1 piece in which a segment end point and
//! a fan-edge crossing share a binary32 station but differ in elevation (the Upper Guadalupe face
//! 567582 tie). One line per tie: face, segment, tile, which end, both elevations, and which one
//! the sort leaves later. Single-source terrains only (it ignores the stitch TIN).
//! `cargo run --release -p ras-preprocess-stage4 --example endpoint_tie_scan -- <g.hdf>`
use ras_commander_fast_preprocess_core::Point;
use ras_commander_fast_preprocess_core::face_profile::{
    SortAlgorithm, TileView, grown_capacity, rasterize_segment, roughly_contains,
    sample_segment_on_tile, sort_by_station,
};
use ras_commander_fast_preprocess_hdf::{GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::stage1::FacePolylines;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = GeometryHdf::open(&a[1]).unwrap();
    let area = g.read_area(None).unwrap();
    let tf = area.attributes.terrain_filename.clone().unwrap();
    let thdf = resolve_terrain_hdf(std::path::Path::new(&a[1]), &tf).unwrap();
    let t = ras_commander_fast_preprocess_stage4::Terrain::open(&thdf, 1 << 30).unwrap();
    let poly = FacePolylines::from_area(&area).unwrap();
    for (si, src) in t.sources.iter().enumerate() {
        let lv = &src.levels[0];
        let tiles = &lv.render_block_tiles;
        for face in 0..poly.len() {
            let mut start = 0.0;
            for i in 0..poly.segment_count(face) {
                let seg = poly.segment(face, i);
                let len = seg.length();
                let mut c = seg;
                let mut touched = Vec::new();
                if c.clip_to_extent(tiles.min_x, tiles.max_x, tiles.min_y, tiles.max_y) {
                    rasterize_segment(tiles, &c, 0.0, |r, cc| {
                        let n = tiles.cell_index(r, cc) as usize;
                        if lv.tile_has_data[n] && !touched.contains(&n) {
                            touched.push(n);
                        }
                    });
                }
                for &n in &touched {
                    let d = t.tile(si, 0, n).unwrap();
                    let grid = tiles.pixel_subgrid(
                        n as i32 / tiles.cols,
                        n as i32 % tiles.cols,
                        lv.tile_size,
                    );
                    let view = TileView {
                        tile_size: lv.tile_size,
                        values: &d.values,
                        perimeter: &d.perimeter,
                        mask: &d.mask,
                    };
                    let mut piece: Vec<Point> = Vec::new();
                    sample_segment_on_tile(&view, &grid, &seg, len, start, &mut piece);
                    let s0 = start as f32;
                    let s1 = (start + len) as f32;
                    // end points come first in the piece
                    let mut ends: Vec<(usize, &str)> = Vec::new();
                    let mut k = 0;
                    for (lab, s, x, y) in [("A", s0, seg.ax, seg.ay), ("B", s1, seg.bx, seg.by)] {
                        if roughly_contains(&grid, x, y, 1e-7) && k < piece.len() && piece[k].x == s
                        {
                            ends.push((k, lab));
                            k += 1;
                        }
                    }
                    for &(ei, lab) in &ends {
                        let e = piece[ei];
                        let ties: Vec<usize> = (k..piece.len())
                            .filter(|&j| piece[j].x == e.x && piece[j].y != e.y)
                            .collect();
                        if ties.is_empty() {
                            continue;
                        }
                        let cz = piece[ties[0]].y;
                        let later = |mut v: Vec<Point>, cap: usize, algo: SortAlgorithm| -> char {
                            sort_by_station(&mut v, cap, algo);
                            let pe = v.iter().position(|q| q.x == e.x && q.y == e.y).unwrap();
                            let pc = v.iter().position(|q| q.x == e.x && q.y == cz).unwrap();
                            if pe > pc { 'E' } else { 'C' }
                        };
                        let n0 = piece.len();
                        let g0 = grown_capacity(n0);
                        let mut vs = String::new();
                        vs.push(later(piece.clone(), g0, SortAlgorithm::Introsort));
                        vs.push(later(piece.clone(), n0, SortAlgorithm::Introsort));
                        vs.push(later(piece.clone(), g0 * 2, SortAlgorithm::Introsort));
                        let mut v3 = piece.clone();
                        v3.rotate_left(k);
                        vs.push(later(v3, g0, SortAlgorithm::Introsort));
                        let mut v5 = piece.clone();
                        v5[k..].reverse();
                        vs.push(later(v5, g0, SortAlgorithm::Introsort));
                        vs.push(later(piece.clone(), g0, SortAlgorithm::LegacyQuickSort));
                        let mut v6 = piece.clone();
                        v6.sort_by(|a, b| a.x.partial_cmp(&b.x).unwrap());
                        vs.push(
                            if v6.iter().position(|q| q.x == e.x && q.y == e.y)
                                > v6.iter().position(|q| q.x == e.x && q.y == cz)
                            {
                                'E'
                            } else {
                                'C'
                            },
                        );
                        let mut sorted = piece.clone();
                        sort_by_station(&mut sorted, g0, SortAlgorithm::Introsort);
                        let pos_e = sorted
                            .iter()
                            .position(|q| q.x == e.x && q.y == e.y)
                            .unwrap();
                        let pos_c = sorted.iter().position(|q| q.x == e.x && q.y == cz).unwrap();
                        let first_seg = i == 0;
                        let last_seg = i + 1 == poly.segment_count(face);
                        println!(
                            "face {face} seg {i}/{} tile {n} end {lab} station {} end_z {} cross_z {} piece {} end_at_sorted {pos_e} cross_at_sorted {pos_c} later {} face_end {} variants {vs}",
                            poly.segment_count(face),
                            e.x,
                            e.y,
                            piece[ties[0]].y,
                            piece.len(),
                            if pos_e > pos_c { "end" } else { "cross" },
                            (lab == "A" && first_seg) || (lab == "B" && last_seg),
                        );
                        let _ = &vs;
                    }
                }
                start += len;
            }
        }
    }
}
