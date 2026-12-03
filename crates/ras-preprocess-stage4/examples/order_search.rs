//! Diagnostic (workstream M): which per-block fan-edge emission order reproduces native Stage 1
//! on a list of unmodified faces. Each face is rebuilt (pieces sampled with the edge order under
//! test, sorted, thinned, merged in source/tile order, stitch TIN, finish) and compared bitwise
//! with the native profile stored in the geometry.
//! `order_search <g.hdf> <faces.txt> all|current [probe_face]`
//! - `current`: the current order on every face;
//! - `all`: every permutation of the 8 edges, first on `probe_face`, then the survivors on all.
use ras_commander_fast_preprocess_core::Point;
use ras_commander_fast_preprocess_core::face_profile::{
    SortAlgorithm, TileView, filter_keep_list, finish_profile, grown_capacity, rasterize_segment,
    roughly_contains, sort_by_station,
};
use ras_commander_fast_preprocess_hdf::{AreaParts, GeometryHdf, resolve_terrain_hdf};
use ras_commander_fast_preprocess_stage4::stage1::{
    FacePolylines, Stage1Params, Stage1Plan, StoredStitchTin,
};

/// One sampled piece before ordering: end points, then crossings as (block visit, edge, point).
struct Raw {
    a_out: bool,
    ends: Vec<Point>,
    cross: Vec<(u32, u8, Point)>,
}

struct FaceRaw {
    /// Per source: pieces in first-touch tile order then segment order.
    sources: Vec<Vec<Raw>>,
    len: f64,
    tin: Vec<Point>,
}

fn raw_params(
    s: &ras_commander_fast_preprocess_core::face_profile::Seg,
    e: &ras_commander_fast_preprocess_core::face_profile::Seg,
) -> (f64, f64) {
    let num = s.bx - s.ax;
    let num2 = s.by - s.ay;
    let num3 = e.bx - e.ax;
    let num4 = e.by - e.ay;
    let num5 = num4 * num - num3 * num2;
    let num6 = s.ay - e.ay;
    let num7 = s.ax - e.ax;
    (
        (num3 * num6 - num4 * num7) / num5,
        (num * num6 - num2 * num7) / num5,
    )
}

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

fn build(fr: &FaceRaw, rank: &[u8; 8], ends_last: bool, tol: f32) -> Vec<Point> {
    let algo = SortAlgorithm::Introsort;
    let mut profile: Vec<Point> = Vec::new();
    let mut cap = 0usize;
    let mut keep = Vec::new();
    for src in &fr.sources {
        let mut add: Vec<Point> = Vec::new();
        let rev_tiles = std::env::var_os("REV_TILES").is_some();
        let order: Vec<&Raw> = if rev_tiles {
            src.iter().rev().collect()
        } else {
            src.iter().collect()
        };
        for r in order {
            let mut c: Vec<&(u32, u8, Point)> = r.cross.iter().collect();
            let rv = match std::env::var("VISIT").as_deref() {
                Ok("rev") => true,
                Ok("rev-aout") => r.a_out,
                _ => false,
            };
            if rv {
                c.sort_by_key(|x| (std::cmp::Reverse(x.0), rank[x.1 as usize]));
            } else {
                c.sort_by_key(|x| (x.0, rank[x.1 as usize]));
            }
            let mut piece: Vec<Point> = Vec::with_capacity(r.ends.len() + c.len());
            if !ends_last {
                piece.extend_from_slice(&r.ends);
            }
            piece.extend(c.iter().map(|x| x.2));
            if ends_last {
                piece.extend_from_slice(&r.ends);
            }
            let pc = grown_capacity(piece.len());
            match std::env::var("PIECE_SORT").as_deref() {
                Ok("stable") => piece.sort_by(|a, b| a.x.partial_cmp(&b.x).unwrap()),
                Ok("legacy") => sort_by_station(&mut piece, pc, SortAlgorithm::LegacyQuickSort),
                _ => sort_by_station(&mut piece, pc, algo),
            }
            if !piece.is_empty() {
                filter_keep_list(&piece, tol, &mut keep);
                add.extend(keep.iter().map(|&k| piece[k]));
            }
        }
        if !add.is_empty() {
            cap = add_cap(cap, profile.len(), add.len());
            profile.extend_from_slice(&add);
        }
    }
    if !fr.tin.is_empty() {
        cap = add_cap(cap, profile.len(), fr.tin.len());
        profile.extend_from_slice(&fr.tin);
        sort_by_station(&mut profile, cap, algo);
    }
    finish_profile(&mut profile, fr.len, cap, tol, algo);
    profile
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = GeometryHdf::open(&a[1]).unwrap();
    let faces: Vec<usize> = std::fs::read_to_string(&a[2])
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    let mode = a[3].as_str();
    let probe: Option<usize> = a.get(4).and_then(|s| s.parse().ok());
    let area = g
        .read_area_parts(
            None,
            AreaParts {
                face_profiles: true,
                face_tables: false,
                cell_tables: false,
            },
        )
        .unwrap();
    let native = area.faces_profile.as_ref().unwrap();
    let tol: f32 = 0.01;
    let tf = area.attributes.terrain_filename.clone().unwrap();
    let thdf = resolve_terrain_hdf(std::path::Path::new(&a[1]), &tf).unwrap();
    let t = ras_commander_fast_preprocess_stage4::Terrain::open(&thdf, 1 << 30).unwrap();
    let tin = StoredStitchTin::read(&thdf).ok().flatten();
    let poly = FacePolylines::from_area(&area).unwrap();
    let plan = Stage1Plan::new(
        &area,
        &t,
        Stage1Params {
            filter_tol: tol,
            sort: SortAlgorithm::Introsort,
            stitch_tin: true,
            fast_decode: true,
        },
    )
    .unwrap();
    let slot_of: Vec<std::collections::HashMap<usize, usize>> = plan
        .sources
        .iter()
        .map(|b| (0..b.len()).map(|s| (b.tile(s), s)).collect())
        .collect();
    let mut raws: Vec<(usize, FaceRaw)> = Vec::new();
    for &face in &faces {
        let mut fr = FaceRaw {
            sources: Vec::new(),
            len: 0.0,
            tin: Vec::new(),
        };
        for i in 0..poly.segment_count(face) {
            fr.len += poly.segment(face, i).length();
        }
        for (si, src) in t.sources.iter().enumerate() {
            let lv = &src.levels[0];
            let tiles = &lv.render_block_tiles;
            let mut entries: Vec<(usize, usize, f64)> = Vec::new();
            let mut start = 0.0;
            for i in 0..poly.segment_count(face) {
                let seg = poly.segment(face, i);
                let mut c = seg;
                if c.clip_to_extent(tiles.min_x, tiles.max_x, tiles.min_y, tiles.max_y) {
                    rasterize_segment(tiles, &c, 0.0, |r, cc| {
                        let n = tiles.cell_index(r, cc) as usize;
                        if lv.tile_has_data[n] {
                            entries.push((n, i, start));
                        }
                    });
                }
                start += seg.length();
            }
            let mut order: Vec<usize> = Vec::new();
            for e in &entries {
                if !order.contains(&e.0) {
                    order.push(e.0);
                }
            }
            if std::env::var_os("TILE_INDEX").is_some() {
                order.sort();
            } else {
                order.sort_by_key(|n| slot_of[si][n]);
            }
            let mut pieces = Vec::new();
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
                    let (len, st) = (seg.length(), e.2);
                    let mut raw = Raw {
                        a_out: !roughly_contains(&grid, seg.ax, seg.ay, 1e-7),
                        ends: Vec::new(),
                        cross: Vec::new(),
                    };
                    const TOL: f64 = 1e-7;
                    for (x, y, s) in [(seg.ax, seg.ay, st), (seg.bx, seg.by, st + len)] {
                        if roughly_contains(&grid, x, y, TOL) {
                            let z = view.point_elevation(&grid, x, y);
                            if z != -9999.0 {
                                raw.ends.push(Point::new(s as f32, z));
                            }
                        }
                    }
                    let mut visit = 0u32;
                    rasterize_segment(&grid, &seg, TOL, |r, c| {
                        let Some(k) = view.corners(r, c) else { return };
                        let (x0, x1) = (grid.cell_min_x(c), grid.cell_max_x(c));
                        let (y1, y0) = (grid.cell_max_y(r), grid.cell_min_y(r));
                        let (xc, yc) = (grid.cell_center_x(c), grid.cell_center_y(r));
                        let pa = (x0, y1, k.a as f64);
                        let pb = (x1, y1, k.b as f64);
                        let pc = (x1, y0, k.c as f64);
                        let pd = (x0, y0, k.d as f64);
                        let pe = (xc, yc, k.e2 as f64 * 0.5);
                        let edges = [
                            (pe, pa),
                            (pe, pb),
                            (pe, pc),
                            (pe, pd),
                            (pa, pb),
                            (pb, pc),
                            (pc, pd),
                            (pd, pa),
                        ];
                        for (ei, (p, q)) in edges.into_iter().enumerate() {
                            let ed = ras_commander_fast_preprocess_core::face_profile::Seg::new(
                                p.0, p.1, q.0, q.1,
                            );
                            if let Some((t1, t2, _, _)) =
                                ras_commander_fast_preprocess_core::face_profile::intersect_xy(
                                    &seg, &ed, 1e-6,
                                )
                            {
                                let z = (p.2 + (q.2 - p.2) * t2) as f32;
                                if std::env::var_os("ORDER_SEARCH_TIES").is_some() {
                                    let (u1, u2) = raw_params(&seg, &ed);
                                    let s = (st + len * t1) as f32;
                                    for en in raw.ends.iter() {
                                        if en.x == s && en.y != z {
                                            println!(
                                                "tie face {face} station {s} edge {ei} t1 {u1:e} t2 {u2:e} end_z {} cross_z {z}",
                                                en.y
                                            );
                                        }
                                    }
                                }
                                raw.cross.push((
                                    visit,
                                    ei as u8,
                                    Point::new((st + len * t1) as f32, z),
                                ));
                            }
                        }
                        visit += 1;
                    });
                    pieces.push(raw);
                }
            }
            fr.sources.push(pieces);
        }
        if let Some(tin) = &tin {
            fr.tin = tin.polyline_profile(poly.points(face), SortAlgorithm::Introsort);
        }
        raws.push((face, fr));
    }
    let matches = |fr: &FaceRaw, face: usize, rank: &[u8; 8], ends_last: bool| -> bool {
        let p = build(fr, rank, ends_last, tol);
        let nat = native.row(face).unwrap();
        p.len() == nat.len()
            && p.iter()
                .zip(nat)
                .all(|(q, n)| q.x.to_bits() == n[0].to_bits() && q.y.to_bits() == n[1].to_bits())
    };
    let current: [u8; 8] = [0, 1, 2, 3, 4, 5, 6, 7];
    let report = |rank: &[u8; 8], ends_last: bool| {
        let bad: Vec<usize> = raws
            .iter()
            .filter(|(f, fr)| !matches(fr, *f, rank, ends_last))
            .map(|(f, _)| *f)
            .collect();
        println!(
            "rank {rank:?} ends_last {ends_last}: {} / {} bitwise; differing {:?}",
            raws.len() - bad.len(),
            raws.len(),
            &bad[..bad.len().min(20)]
        );
    };
    if mode == "ranks" {
        for spec in a[4].split(';') {
            let v: Vec<u8> = spec.split(',').map(|x| x.trim().parse().unwrap()).collect();
            let mut r = [0u8; 8];
            r.copy_from_slice(&v);
            report(&r, false);
        }
        return;
    }
    if mode == "constraints" {
        for (face, fr) in &raws {
            let mut perm: [u8; 8] = current;
            let mut c = [0usize; 8];
            let mut ok: Vec<[u8; 8]> = Vec::new();
            let mut total = 0usize;
            let chk = |p: &[u8; 8], ok: &mut Vec<[u8; 8]>| {
                if matches(fr, *face, p, false) {
                    ok.push(*p);
                }
            };
            chk(&perm, &mut ok);
            total += 1;
            let mut i = 0;
            while i < 8 {
                if c[i] < i {
                    if i % 2 == 0 {
                        perm.swap(0, i)
                    } else {
                        perm.swap(c[i], i)
                    }
                    chk(&perm, &mut ok);
                    total += 1;
                    c[i] += 1;
                    i = 0;
                } else {
                    c[i] = 0;
                    i += 1;
                }
            }
            if ok.len() == total {
                continue;
            }
            let segs = poly.segment_count(*face);
            let pts = poly.points(*face);
            let (d0, d1) = (pts[segs][0] - pts[0][0], pts[segs][1] - pts[0][1]);
            let mut forced = Vec::new();
            for i in 0..8 {
                for j in 0..8 {
                    if i != j && !ok.is_empty() && ok.iter().all(|p| p[j] < p[i]) {
                        forced.push(format!("{j}<{i}"));
                    }
                }
            }
            println!(
                "face {face} dir ({d0:.1},{d1:.1}) segs {segs} matching {} / {total} current_ok {} forced {:?}",
                ok.len(),
                matches(fr, *face, &current, false),
                forced
            );
        }
        return;
    }
    if mode == "current" {
        report(&current, false);
        report(&current, true);
        return;
    }
    // every permutation (Heap's algorithm), filtered on the probe face first
    let pf = probe.unwrap();
    let (_, pfr) = raws.iter().find(|(f, _)| *f == pf).unwrap();
    let mut perm: [u8; 8] = current;
    let mut c = [0usize; 8];
    let mut survivors: Vec<([u8; 8], bool)> = Vec::new();
    let mut test = |p: &[u8; 8]| {
        for el in [false, true] {
            if matches(pfr, pf, p, el) {
                survivors.push((*p, el));
            }
        }
    };
    test(&perm);
    let mut i = 0;
    while i < 8 {
        if c[i] < i {
            if i % 2 == 0 {
                perm.swap(0, i)
            } else {
                perm.swap(c[i], i)
            }
            test(&perm);
            c[i] += 1;
            i = 0;
        } else {
            c[i] = 0;
            i += 1;
        }
    }
    println!("{} orders reproduce face {pf}", survivors.len());
    for i in 0..8 {
        for j in 0..8 {
            if i != j && survivors.iter().all(|(p, _)| p[i] > p[j]) {
                println!("every surviving order emits edge {j} before edge {i}");
            }
        }
    }
    println!(
        "ends_last survivors: {}",
        survivors.iter().filter(|s| s.1).count()
    );
    if std::env::var_os("ORDER_SEARCH_FULL").is_none() {
        return;
    }
    let mut best: Vec<(usize, [u8; 8], bool)> = survivors
        .iter()
        .map(|(p, el)| {
            (
                raws.iter()
                    .filter(|(f, fr)| matches(fr, *f, p, *el))
                    .count(),
                *p,
                *el,
            )
        })
        .collect();
    best.sort_by(|a, b| b.0.cmp(&a.0));
    for (n, p, el) in best.iter().take(10) {
        println!("rank {p:?} ends_last {el}: {n} / {}", raws.len());
    }
}
