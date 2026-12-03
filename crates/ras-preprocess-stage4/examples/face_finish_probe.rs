//! Diagnostic (workstream M): rebuild one unmodified face's Stage 1 profile step by step (per-tile
//! pieces sorted and thinned, merged in source/tile order, stitch TIN added, finished), and print
//! the final profile. `--variant` reorders the per-tile piece before its sort to test tie rules.
//! `cargo run --release -p ras-preprocess-stage4 --example face_finish_probe -- <g.hdf> <face> [variant]`
use ras_commander_fast_preprocess_core::Point;
use ras_commander_fast_preprocess_core::face_profile::{
    SortAlgorithm, TileView, filter_keep_list, finish_profile, grown_capacity, rasterize_segment,
    sample_segment_on_tile, sort_by_station,
};
use ras_commander_fast_preprocess_hdf::{GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::stage1::{FacePolylines, StoredStitchTin};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = GeometryHdf::open(&a[1]).unwrap();
    let face: usize = a[2].parse().unwrap();
    let variant = a.get(3).cloned().unwrap_or_default();
    let area = g.read_area(None).unwrap();
    let tol: f32 = 0.01;
    let tf = area.attributes.terrain_filename.clone().unwrap();
    let thdf = resolve_terrain_hdf(std::path::Path::new(&a[1]), &tf).unwrap();
    let t = ras_commander_fast_preprocess_stage4::Terrain::open(&thdf, 1 << 28).unwrap();
    let poly = FacePolylines::from_area(&area).unwrap();
    let algo = SortAlgorithm::Introsort;
    let mut profile: Vec<Point> = Vec::new();
    let mut cap_total = 0usize;
    fn add_cap(cap: usize, size: usize, count: usize) -> usize {
        let min = size + count;
        if count == 0 || cap >= min {
            return cap;
        }
        let mut n = if cap == 0 { 4 } else { cap * 2 };
        if n < min {
            n = min;
        }
        n
    }
    let mut poly_len = 0.0;
    for i in 0..poly.segment_count(face) {
        poly_len += poly.segment(face, i).length();
    }
    for (si, src) in t.sources.iter().enumerate() {
        let lv = &src.levels[0];
        let tiles = &lv.render_block_tiles;
        let mut start = 0.0;
        // first-touch order of tiles for this face
        let mut entries: Vec<(usize, usize, f64)> = Vec::new();
        for i in 0..poly.segment_count(face) {
            let seg = poly.segment(face, i);
            let len = seg.length();
            let mut c = seg;
            if c.clip_to_extent(tiles.min_x, tiles.max_x, tiles.min_y, tiles.max_y) {
                rasterize_segment(tiles, &c, 0.0, |r, cc| {
                    let n = tiles.cell_index(r, cc) as usize;
                    if lv.tile_has_data[n] {
                        entries.push((n, i, start));
                    }
                });
            }
            start += len;
        }
        let mut order: Vec<usize> = Vec::new();
        for e in &entries {
            if !order.contains(&e.0) {
                order.push(e.0);
            }
        }
        let mut add: Vec<Point> = Vec::new();
        for n in order {
            let d = t.tile(si, 0, n).unwrap();
            let grid =
                tiles.pixel_subgrid(n as i32 / tiles.cols, n as i32 % tiles.cols, lv.tile_size);
            let view = TileView {
                tile_size: lv.tile_size,
                values: &d.values,
                perimeter: &d.perimeter,
                mask: &d.mask,
            };
            for e in entries.iter().filter(|e| e.0 == n) {
                let seg = poly.segment(face, e.1);
                if variant == "grid" {
                    let (c, xf) = grid.col_and_fraction(seg.bx);
                    let (r, yf) = grid.row_and_fraction(seg.by);
                    let (ca, xfa) = grid.col_and_fraction(seg.ax);
                    let (ra, yfa) = grid.row_and_fraction(seg.ay);
                    println!(
                        "# tile {n}: grid min ({:.6},{:.6}) max ({:.6},{:.6}) cell {} rows {} cols {}; A rc ({ra},{ca}) frac ({xfa},{yfa}); B rc ({r},{c}) frac ({xf},{yf}) y-cellmax {:.9} y-cellmin {:.9} corners {:?}",
                        grid.min_x,
                        grid.min_y,
                        grid.max_x,
                        grid.max_y,
                        grid.cell_size,
                        grid.rows,
                        grid.cols,
                        grid.cell_max_y(r),
                        grid.cell_min_y(r),
                        view.corners(r, c)
                    );
                    let _ = (xf, yf);
                }
                let mut piece = Vec::new();
                sample_segment_on_tile(&view, &grid, &seg, seg.length(), e.2, &mut piece);
                if variant == "ends-last" {
                    // move leading end points (those at the segment's start/end station) to the back
                    let s0 = e.2 as f32;
                    let s1 = (e.2 + seg.length()) as f32;
                    let mut k = 0;
                    while k < piece.len() && k < 2 && (piece[k].x == s0 || piece[k].x == s1) {
                        k += 1;
                    }
                    piece.rotate_left(k);
                }
                if variant.starts_with("clip") {
                    let mut c = seg;
                    if c.clip_to_extent(grid.min_x, grid.max_x, grid.min_y, grid.max_y) {
                        let mut pre = Vec::new();
                        for (ox, oy, nx, ny) in
                            [(seg.ax, seg.ay, c.ax, c.ay), (seg.bx, seg.by, c.bx, c.by)]
                        {
                            if ox != nx || oy != ny {
                                let d = ((nx - seg.ax).powi(2) + (ny - seg.ay).powi(2)).sqrt();
                                let z = view.point_elevation(&grid, nx, ny);
                                println!("# clip end at station {} z {}", e.2 + d, z);
                                if z != -9999.0 {
                                    pre.push(Point::new((e.2 + d) as f32, z));
                                }
                            }
                        }
                        if variant == "clip-front" {
                            pre.extend_from_slice(&piece);
                            piece = pre;
                        } else {
                            piece.extend_from_slice(&pre);
                        }
                    }
                }
                let cap = grown_capacity(piece.len());
                sort_by_station(&mut piece, cap, algo);
                if variant == "tie-swap" && piece.len() > 1 {
                    let m = piece.len();
                    if piece[m - 1].x == piece[m - 2].x {
                        piece.swap(m - 1, m - 2);
                    }
                }
                if variant == "drop-end-dup" && piece.len() > 1 {
                    let m = piece.len();
                    if piece[m - 1].x == piece[m - 2].x {
                        piece.remove(m - 1);
                    }
                }
                let mut keep = Vec::new();
                filter_keep_list(&piece, tol, &mut keep);
                let piece: Vec<Point> = keep.iter().map(|&k| piece[k]).collect();
                println!(
                    "# source {si} tile {n} seg {} piece {} pts, tail {:?}",
                    e.1,
                    piece.len(),
                    piece
                        .iter()
                        .rev()
                        .take(3)
                        .map(|q| (q.x, q.y))
                        .collect::<Vec<_>>()
                );
                add.extend_from_slice(&piece);
            }
        }
        cap_total = add_cap(cap_total, profile.len(), add.len());
        profile.extend_from_slice(&add);
    }
    if let Ok(Some(tin)) = StoredStitchTin::read(&thdf) {
        let add = tin.polyline_profile(poly.points(face), algo);
        println!("# stitch tin {} pts", add.len());
        if !add.is_empty() {
            cap_total = add_cap(cap_total, profile.len(), add.len());
            profile.extend_from_slice(&add);
            sort_by_station(&mut profile, cap_total, algo);
        }
    }
    println!("# raw merged {} pts", profile.len());
    finish_profile(&mut profile, poly_len, cap_total, tol, algo);
    println!("# final {} pts", profile.len());
    for q in &profile {
        println!("{:.6} {:.6}", q.x, q.y);
    }
}
