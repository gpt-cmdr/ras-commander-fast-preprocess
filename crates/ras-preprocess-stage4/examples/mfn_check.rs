//! Stage 2 + Stage 3 against native face tables, with Stage 1 taken from the stored native
//! `Faces Profile` (workstream S). Lists the faces whose `Faces Area Elevation` row or
//! `Faces Low Elevation Centroid` differs, and prints the Multiple Face Mann n profile of chosen
//! faces.
//!
//! ```text
//! cargo run --release -p ras-preprocess-stage4 --example mfn_check -- <g.hdf> [--area NAME] [--dump f1,f2] [--native-n f1]
//! ```

use std::path::PathBuf;

use ras_commander_fast_preprocess_core::roughness::pack_profiles;
use ras_commander_fast_preprocess_core::{
    FaceRoughness, FaceTableParams, Units, compute_face_tables,
};
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_terrain::stage2::{Stage2Options, compute_stage2_area};

fn main() {
    let mut args = std::env::args().skip(1);
    let g_path = PathBuf::from(
        args.next()
            .expect("usage: mfn_check <g.hdf> [--area NAME] [--dump f,..]"),
    );
    let (mut area_name, mut dump, mut search, mut tries) = (
        None,
        Vec::<usize>::new(),
        Vec::<usize>::new(),
        Vec::<String>::new(),
    );
    while let Some(a) = args.next() {
        match a.as_str() {
            "--area" => area_name = args.next(),
            "--search" => {
                search = args
                    .next()
                    .unwrap()
                    .split(',')
                    .map(|s| s.parse().unwrap())
                    .collect()
            }
            "--try" => tries.push(args.next().unwrap()),
            "--dump" => {
                dump = args
                    .next()
                    .unwrap()
                    .split(',')
                    .map(|s| s.parse().unwrap())
                    .collect()
            }
            o => panic!("unknown argument {o}"),
        }
    }
    let g = GeometryHdf::open(&g_path).unwrap();
    let names = match area_name {
        Some(n) => vec![n],
        None => g.area_names().unwrap(),
    };
    let options = Stage2Options::native_compatible().for_geometry();
    for name in names {
        let area = g.read_area(Some(&name)).unwrap();
        let t0 = std::time::Instant::now();
        let s2 = compute_stage2_area(&g, &area, &options).unwrap();
        let t2 = t0.elapsed().as_secs_f64();
        let tol = area.tolerances();
        let params = FaceTableParams {
            elev_tol: tol.face_area_elevation.unwrap(),
            conveyance_ratio_tol: tol.face_conveyance_ratio.unwrap(),
            laminar_depth: tol.laminar_depth.unwrap(),
            units: if area.root.is_us_customary().unwrap_or(true) {
                Units::UsCustomary
            } else {
                Units::Si
            },
        };
        let prof = area.faces_profile.as_ref().unwrap();
        let packed;
        let roughness = match &s2.mfn_profiles {
            Some(p) => {
                packed = pack_profiles(p);
                FaceRoughness::Multi {
                    face_n: &s2.face_n,
                    mesh_n: s2.n0,
                    mann_info: &packed.0,
                    mann_values: &packed.1,
                }
            }
            None => FaceRoughness::Single { face_n: &s2.face_n },
        };
        let s3 = compute_face_tables(&prof.info, &prof.values, roughness, &params).unwrap();
        let native = area.faces_area_elevation.as_ref().unwrap();
        let mut fae = Vec::new();
        let mut max_n = 0f32;
        for f in 0..s3.info.len() {
            let [s, n] = s3.info[f];
            let rust = &s3.values[s as usize..(s + n) as usize];
            let nat = native.row(f).unwrap_or(&[]);
            let same = nat.len() == rust.len()
                && rust
                    .iter()
                    .flatten()
                    .zip(nat.iter().flatten())
                    .all(|(a, b)| a.to_bits() == b.to_bits());
            if !same {
                fae.push(f);
                if nat.len() == rust.len() {
                    for (a, b) in rust.iter().zip(nat) {
                        max_n = max_n.max((a[3] - b[3]).abs());
                    }
                }
            }
        }
        let lec_n = area.faces_low_elevation_centroid.as_deref().unwrap_or(&[]);
        let lec: Vec<usize> = (0..lec_n.len())
            .filter(|&f| s3.low_elevation_centroid[f].to_bits() != lec_n[f].to_bits())
            .collect();
        println!(
            "{name}: stage2 {t2:.1}s; FAE {} (max |dn| same-count {max_n}) {:?}",
            fae.len(),
            &fae[..fae.len().min(60)]
        );
        println!("  LEC {} {:?}", lec.len(), &lec[..lec.len().min(60)]);
        // Per face, per breakpoint: the f32 ulp offsets of its station that make the face table
        // bitwise with native (others unchanged), and whether dropping it does.
        // `--try face:s,n;s,n|s,n;...`: is any of the given profiles bitwise with native?
        for t in &tries {
            let (fs, rest) = t.split_once(':').unwrap();
            let f: usize = fs.parse().unwrap();
            let [ps, pn] = prof.info[f];
            let pv = &prof.values[ps as usize..(ps + pn) as usize];
            let nat = native.row(f).unwrap_or(&[]);
            for cand in rest.split('|') {
                let m: Vec<[f32; 2]> = cand
                    .split(';')
                    .map(|q| {
                        let (a, b) = q.split_once(',').unwrap();
                        [a.parse().unwrap(), b.parse().unwrap()]
                    })
                    .collect();
                let r = FaceRoughness::Multi {
                    face_n: &s2.face_n[f..f + 1],
                    mesh_n: s2.n0,
                    mann_info: &[[0, m.len() as i32]],
                    mann_values: &m,
                };
                let tt = compute_face_tables(&[[0, pn]], pv, r, &params).unwrap();
                let ok = tt.values.len() == nat.len()
                    && tt
                        .values
                        .iter()
                        .flatten()
                        .zip(nat.iter().flatten())
                        .all(|(a, b)| a.to_bits() == b.to_bits());
                println!("  try face {f} {cand}: {ok}");
            }
        }
        for &f in &search {
            let Some(p) = &s2.mfn_profiles else { break };
            let [ps, pn] = prof.info[f];
            let pv = &prof.values[ps as usize..(ps + pn) as usize];
            let nat = native.row(f).unwrap_or(&[]);
            let eval = |m: &[[f32; 2]]| -> bool {
                let r = FaceRoughness::Multi {
                    face_n: &s2.face_n[f..f + 1],
                    mesh_n: s2.n0,
                    mann_info: &[[0, m.len() as i32]],
                    mann_values: m,
                };
                let t = compute_face_tables(&[[0, pn]], pv, r, &params).unwrap();
                t.values.len() == nat.len()
                    && t.values
                        .iter()
                        .flatten()
                        .zip(nat.iter().flatten())
                        .all(|(a, b)| a.to_bits() == b.to_bits())
            };
            let base = p[f].clone();
            println!("  search face {f}: base {:?} bitwise {}", base, eval(&base));
            // One extra breakpoint with the n already in force there, every 0.25 station unit.
            let last = pv[pv.len() - 1][0];
            let mut adds = Vec::new();
            let mut s = 0.25f32;
            while s < last {
                let mut m = base.clone();
                let k = m.iter().position(|q| q[0] > s).unwrap_or(m.len());
                let n_here = m[k.saturating_sub(1)][1];
                m.insert(k, [s, n_here]);
                if eval(&m) {
                    adds.push(s);
                }
                s += 0.25;
            }
            if !adds.is_empty() {
                println!(
                    "    add same-n breakpoint matches at {} stations: {:?}",
                    adds.len(),
                    &adds[..adds.len().min(12)]
                );
            }
            println!("    n0 {} face_n {}", s2.n0, s2.face_n[f]);
            for n_add in [
                s2.n0, 0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.06, 0.07, 0.08, 0.1, 0.12,
            ] {
                let mut adds = Vec::new();
                let mut s = 0.25f32;
                while s < last {
                    let mut m = base.clone();
                    let k = m.iter().position(|q| q[0] > s).unwrap_or(m.len());
                    m.insert(k, [s, n_add]);
                    if eval(&m) {
                        adds.push(s);
                    }
                    s += 0.25;
                }
                if !adds.is_empty() {
                    println!(
                        "    add n {n_add} breakpoint matches at {} stations: {:?}",
                        adds.len(),
                        &adds[..adds.len().min(12)]
                    );
                }
            }
            for b in 0..base.len() {
                let mut hits = Vec::new();
                for k in -20000i32..=20000 {
                    let mut m = base.clone();
                    let x = m[b][0];
                    let bits = x.to_bits() as i64 + if x >= 0.0 { k as i64 } else { -(k as i64) };
                    if bits < 0 {
                        continue;
                    }
                    m[b][0] = f32::from_bits(bits as u32);
                    if eval(&m) {
                        hits.push(k);
                    }
                }
                let mut m = base.clone();
                m.remove(b);
                let drop = eval(&m);
                let range = if hits.is_empty() {
                    String::from("none")
                } else {
                    format!("{}..{} ({})", hits[0], hits[hits.len() - 1], hits.len())
                };
                println!(
                    "    bp {b} x {} n {}: ulp offsets {range}; drop {drop}",
                    base[b][0], base[b][1]
                );
            }
        }
        for &f in &dump {
            if let Some(p) = &s2.mfn_profiles {
                println!("  face {f} mfn {:?}", p[f]);
            }
            let [s, n] = s3.info[f];
            let rust = &s3.values[s as usize..(s + n) as usize];
            let nat = native.row(f).unwrap_or(&[]);
            println!("  face {f} rows rust {} native {}", rust.len(), nat.len());
            for k in 0..rust.len().max(nat.len()) {
                let r = rust.get(k).map(|v| format!("{:?}", v)).unwrap_or_default();
                let q = nat.get(k).map(|v| format!("{:?}", v)).unwrap_or_default();
                let mark = if r == q { " " } else { "*" };
                println!("   {mark} {k:3} R {r:60} N {q}");
            }
        }
    }
}
