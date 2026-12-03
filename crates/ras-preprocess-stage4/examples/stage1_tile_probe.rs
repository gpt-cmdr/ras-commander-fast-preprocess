//! Diagnostic (workstreams D, H): time terrain tile decodes through terrio and through the
//! `tiff` crate fast decoder, and check that both give the same values, at every pyramid level.
//! `cargo run --release -p ras-preprocess-stage4 --example stage1_tile_probe -- <Terrain.hdf> [n per level|all]`
use std::time::Instant;

use ras_commander_fast_preprocess_stage4::terrain::{FastTileDecoder, TerrainOptions, TiffIo};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = ras_commander_fast_preprocess_stage4::Terrain::open_with(
        std::path::Path::new(&a[1]),
        TerrainOptions::new(1 << 30),
    )
    .unwrap();
    let n: usize = match a.get(2).map(String::as_str) {
        Some("all") => usize::MAX,
        Some(s) => s.parse().unwrap_or(50),
        None => 50,
    };
    let mut bad = 0usize;
    for (si, src) in t.sources.iter().enumerate() {
        for (li, lv) in src.levels.iter().enumerate() {
            let fast = match FastTileDecoder::open(
                &src.path,
                lv,
                src.nodata(),
                TiffIo::Buffered(256 << 10),
            ) {
                Ok(f) => f,
                Err(e) => {
                    eprintln!("source {si} level {li}: no fast decoder ({e})");
                    continue;
                }
            };
            // Spread the sample over the level.
            let with_data: Vec<usize> = (0..lv.tile_has_data.len())
                .filter(|&i| lv.tile_has_data[i])
                .collect();
            let step = (with_data.len() / n.min(with_data.len()).max(1)).max(1);
            let tiles: Vec<usize> = with_data.iter().copied().step_by(step).take(n).collect();
            let s = Instant::now();
            let reference: Vec<_> = tiles
                .iter()
                .map(|&i| src.load_values_terrio(li, i).unwrap())
                .collect();
            let terrio_s = s.elapsed();
            let s = Instant::now();
            let (mut diff, mut fallback) = (0usize, 0usize);
            for (k, &i) in tiles.iter().enumerate() {
                match fast.decode(i) {
                    Some(v) => {
                        if v.len() != reference[k].len()
                            || v.iter()
                                .zip(reference[k].iter())
                                .any(|(a, b)| a.to_bits() != b.to_bits())
                        {
                            diff += 1;
                        }
                    }
                    None => fallback += 1,
                }
            }
            bad += diff;
            eprintln!(
                "source {si} {} level {li}: {} of {} tiles, terrio {:?}, tiff {:?}, differing tiles {diff}, fallbacks {fallback}",
                src.name,
                tiles.len(),
                with_data.len(),
                terrio_s,
                s.elapsed()
            );
        }
    }
    std::process::exit(if bad == 0 { 0 } else { 1 });
}
