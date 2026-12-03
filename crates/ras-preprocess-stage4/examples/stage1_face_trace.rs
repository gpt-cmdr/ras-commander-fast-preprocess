//! Diagnostic (workstream D): the raw Stage 1 piece of one face on each tile, before sorting.
//! `cargo run --release -p ras-preprocess-stage4 --example stage1_face_trace -- <g.hdf> <face>`
use ras_commander_fast_preprocess_core::face_profile::{
    TileView, rasterize_segment, sample_segment_on_tile,
};
use ras_commander_fast_preprocess_hdf::{GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::stage1::FacePolylines;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = GeometryHdf::open(&a[1]).unwrap();
    let face: usize = a[2].parse().unwrap();
    let area = g.read_area(None).unwrap();
    let tf = area.attributes.terrain_filename.clone().unwrap();
    let thdf = resolve_terrain_hdf(std::path::Path::new(&a[1]), &tf).unwrap();
    let t = ras_commander_fast_preprocess_stage4::Terrain::open(&thdf, 1 << 28).unwrap();
    let poly = FacePolylines::from_area(&area).unwrap();
    println!("face {face} points {:?}", poly.points(face));
    for (si, src) in t.sources.iter().enumerate() {
        let lv = &src.levels[0];
        let tiles = &lv.render_block_tiles;
        let mut start = 0.0;
        for i in 0..poly.segment_count(face) {
            let seg = poly.segment(face, i);
            let len = seg.length();
            let mut c = seg;
            let mut touched = Vec::new();
            if c.clip_to_extent(tiles.min_x, tiles.max_x, tiles.min_y, tiles.max_y) {
                rasterize_segment(tiles, &c, 0.0, |r, cc| {
                    touched.push(tiles.cell_index(r, cc) as usize)
                });
            }
            for n in touched {
                if !lv.tile_has_data[n] {
                    continue;
                }
                let d = t.tile(si, 0, n).unwrap();
                let (p, m) = (&d.perimeter[..], &d.mask[..]);
                let grid =
                    tiles.pixel_subgrid(n as i32 / tiles.cols, n as i32 % tiles.cols, lv.tile_size);
                let view = TileView {
                    tile_size: lv.tile_size,
                    values: &d.values,
                    perimeter: p,
                    mask: m,
                };
                let mut piece = Vec::new();
                sample_segment_on_tile(&view, &grid, &seg, len, start, &mut piece);
                println!(
                    "source {si} seg {i} tile {n}: {:?}",
                    piece.iter().map(|q| (q.x, q.y)).collect::<Vec<_>>()
                );
            }
            start += len;
        }
    }
}
