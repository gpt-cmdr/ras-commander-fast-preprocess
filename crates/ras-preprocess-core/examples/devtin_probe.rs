//! Containment probe for workstream R: reads a polygon's stored parts and sample points from a
//! text file and prints, per point, the stored-ring even-odd test, the converted-ring even-odd
//! test, the DevTin containment and whether the walk ended on a two-cycle.
//!
//! Input: `filter 0|1`, `parts N`, then per part `n` and n lines `x y`; `points M` and M lines
//! `x y` (decimal round-trip doubles).
//! ```text
//! cargo run --release -p ras-preprocess-core --example devtin_probe -- <in.txt>
//! ```
use ras_commander_fast_preprocess_core::delaunay::{DevTin, convert_parts};
use ras_commander_fast_preprocess_core::landcover::{
    RegionPolygon, filtered_classification_polygon,
};

fn main() {
    let path = std::env::args()
        .nth(1)
        .expect("usage: devtin_probe <in.txt>");
    let text = std::fs::read_to_string(path).unwrap();
    let mut it = text.split_ascii_whitespace();
    let mut next = || it.next().unwrap();
    assert_eq!(next(), "filter");
    let filter = next() == "1";
    assert_eq!(next(), "parts");
    let np: usize = next().parse().unwrap();
    let mut parts = Vec::new();
    for _ in 0..np {
        let n: usize = next().parse().unwrap();
        let p: Vec<[f64; 2]> = (0..n)
            .map(|_| [next().parse().unwrap(), next().parse().unwrap()])
            .collect();
        parts.push(p);
    }
    assert_eq!(next(), "points");
    let m: usize = next().parse().unwrap();
    let pts: Vec<[f64; 2]> = (0..m)
        .map(|_| [next().parse().unwrap(), next().parse().unwrap()])
        .collect();
    let parts = if filter {
        filtered_classification_polygon(&parts)
    } else {
        parts
    };
    let stored = RegionPolygon::new(parts.clone());
    let ring = convert_parts(&parts);
    let mut closed = ring.clone();
    closed.push(ring[0]);
    let conv = RegionPolygon::new(vec![closed]);
    eprintln!("parts {} ring points {}", parts.len(), ring.len());
    let tin = match DevTin::new(&ring) {
        Ok(t) => t,
        Err(e) => {
            println!("ERROR {}", e.0);
            return;
        }
    };
    eprintln!("triangles {}", tin.triangle_count());
    if let Ok(f) = std::env::var("PROBE_FLAGGED") {
        let mut o = String::new();
        for (a, b) in tin.flagged_edges() {
            o += &format!(
                "{:?} {:?} {:?} {:?}
",
                a[0], a[1], b[0], b[1]
            );
        }
        std::fs::write(f, o).unwrap();
    }
    let zero = std::env::var("PROBE_START").as_deref() == Ok("zero");
    let mut start = 0i32;
    for p in &pts {
        if zero {
            start = 0;
        }
        let l = tin.locate(start, p[0], p[1]);
        let inside = tin.contains_from(&mut start, p[0], p[1]);
        let b = tin.brute_locate(p[0], p[1]);
        println!(
            "{} {} {} {} {}",
            stored.contains(p[0], p[1]) as u8,
            conv.contains(p[0], p[1]) as u8,
            inside as u8,
            l.two_cycle as u8,
            (!tin.is_deleted(b)) as u8
        );
        if std::env::var("PROBE_ALLSTARTS").is_ok() {
            let (mut tc, mut ins, mut off) = (0usize, 0usize, 0usize);
            for s0 in 0..tin.triangle_count() as i32 {
                let l = tin.locate(s0, p[0], p[1]);
                if l.triangle < 0 {
                    off += 1;
                    continue;
                }
                if l.two_cycle {
                    tc += 1;
                }
                if !tin.is_deleted(l.triangle) {
                    ins += 1;
                }
            }
            println!(
                "  starts {} two-cycle {tc} live {ins} off-mesh {off}",
                tin.triangle_count()
            );
        }
        if std::env::var("PROBE_PATH").is_ok() {
            for (a, b) in tin.flood_path(p[0], p[1]) {
                println!("  edge {:?} {:?} {:?} {:?}", a[0], a[1], b[0], b[1]);
            }
        }
    }
}
