//! Print a culvert's weir-mode intervals and weir flow at energies
//! Usage: culvert_weir_spans <geometry.hdf> <name-substring> <E> [recv_E recv_stage]
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{PowerBody, culvert::*, read_geometry, set_power_body};

fn main() -> Result<()> {
    set_power_body(PowerBody::L9);
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let geometry = read_geometry(&hdf)?;
    let e: f32 = a[3].parse()?;
    let re: f32 = a.get(4).map_or(f32::MIN, |v| v.parse().unwrap());
    let rs: f32 = a.get(5).map_or(f32::MIN, |v| v.parse().unwrap());
    for (name, c) in read_culverts_with(&hdf, &[], Some(&geometry))? {
        if !name.contains(&a[2]) {
            continue;
        }
        let c = c?;
        let road = c.roadway.as_ref().unwrap();
        let s = road.section.as_ref().unwrap();
        println!(
            "{name}: banks {:?} cuts {:?} blocks {:?}",
            road.banks, s.manning_cuts, s.blocks
        );
        println!(
            "profile ({}): {:?}",
            s.points.len(),
            &s.points[..s.points.len().min(12)]
        );
        if std::env::var_os("ALLPTS").is_some() {
            for p in &s.points {
                println!("  pt {} {}", p[0], p[1]);
            }
        }
        println!(
            "profile tail: {:?}",
            &s.points[s.points.len().saturating_sub(6)..]
        );
        let iv = s.intervals(e);
        for w in iv.windows(2) {
            if w[0].2 != w[1].2 || std::env::var_os("ALLIV").is_some() {
                println!("  boundary {:?} -> {:?}", w[0], w[1]);
            }
        }
        println!("  last {:?}", iv.last());
        println!("intervals ({}): {:?}", iv.len(), &iv[..iv.len().min(12)]);
        let w = road.flow(e, re, rs);
        println!(
            "W = {} {:?} (bits {:08x})",
            w.total,
            w.split,
            w.total.to_bits()
        );
    }
    Ok(())
}
