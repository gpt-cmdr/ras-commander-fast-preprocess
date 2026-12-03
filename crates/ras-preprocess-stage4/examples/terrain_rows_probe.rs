//! Diagnostic (workstream H): time lazy `Mask`/`Perimeter` row reads of one terrain.
//! `cargo run --release -p ras-preprocess-stage4 --example terrain_rows_probe -- <Terrain.hdf> [n] [level]`
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: usize = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(200);
    let level: usize = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(0);
    let t = Instant::now();
    let terrain =
        ras_commander_fast_preprocess_stage4::Terrain::open(std::path::Path::new(&a[1]), 1 << 30)
            .unwrap();
    eprintln!("open {:?}", t.elapsed());
    for src in &terrain.sources {
        let lv = &src.levels[level];
        let with: Vec<usize> = (0..lv.tile_has_data.len())
            .filter(|&i| lv.tile_has_data[i])
            .collect();
        let seq: Vec<usize> = with.iter().copied().take(n).collect();
        let step = (with.len() / n.max(1)).max(1);
        let spread: Vec<usize> = with.iter().copied().step_by(step).take(n).collect();
        for (label, tiles) in [("sequential", &seq), ("spread", &spread)] {
            let t = Instant::now();
            for &i in tiles.iter() {
                src.tile_rows(level, i).unwrap();
            }
            let dt = t.elapsed();
            eprintln!(
                "{} level {level} {label}: {} tiles in {:?} ({:.1} us/tile)",
                src.name,
                tiles.len(),
                dt,
                dt.as_secs_f64() * 1e6 / tiles.len() as f64
            );
        }
    }
}
