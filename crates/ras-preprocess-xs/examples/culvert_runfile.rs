//! Probe: the run file's culvert internal sections against the
//! profiles Rust builds from the deck and the bounding sections' data.
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{culvert::*, read_geometry};

fn bits(a: &[[f32; 2]], b: &[[f32; 2]]) -> Option<usize> {
    if a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| x[0].to_bits() == y[0].to_bits() && x[1].to_bits() == y[1].to_bits())
    {
        None
    } else {
        Some(
            a.iter()
                .zip(b)
                .position(|(x, y)| {
                    x[0].to_bits() != y[0].to_bits() || x[1].to_bits() != y[1].to_bits()
                })
                .unwrap_or(a.len().min(b.len())),
        )
    }
}

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let run = runfile::RunFile::read(std::path::Path::new(&args[2]))?;
    println!(
        "job control {:?} weir exponent {}",
        run.job_control,
        run.weir_exponent()?
    );
    let geometry = read_geometry(&hdf)?;
    let mut same = [0usize; 4];
    let mut total = 0;
    for (name, c) in read_culverts_with(&hdf, &[], Some(&geometry))? {
        let c = match c {
            Ok(c) => c,
            Err(e) => {
                println!("{name}: {e:#}");
                continue;
            }
        };
        let key = run.culverts.keys().find(|(_, reach, rs)| {
            name.ends_with(&format!("({rs})")) && name.contains(reach.as_str())
        });
        let Some(key) = key else {
            println!("{name}: no run-file node");
            continue;
        };
        let rc = &run.culverts[key];
        let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
        let bound = [find(&c.upstream_section), find(&c.downstream_section)];
        for k in 0..2 {
            total += 1;
            let r = &rc.internal[k];
            let mine = c
                .internal_profiles
                .as_ref()
                .map(|p| p[k].clone())
                .unwrap_or_default();
            let p = bits(&mine, &r.points);
            let m = bits(&bound[k].manning, &r.manning);
            let b = bound[k]
                .banks
                .iter()
                .zip(&r.banks)
                .all(|(x, y)| x.to_bits() == y.to_bits());
            let i = bound[k].ineffective.len() == r.ineffective.len()
                && bound[k]
                    .ineffective
                    .iter()
                    .zip(&r.ineffective)
                    .all(|(x, y)| {
                        x.left.to_bits() == y.left.to_bits()
                            && x.right.to_bits() == y.right.to_bits()
                            && x.elevation.to_bits() == y.elevation.to_bits()
                            && x.permanent == y.permanent
                    });
            same[0] += p.is_none() as usize;
            same[1] += m.is_none() as usize;
            same[2] += b as usize;
            same[3] += i as usize;
            if p.is_some() || m.is_some() || !b || !i {
                println!(
                    "{name} side {k}: profile {} (rust {} run {}) first {:?}: rust {:?} run {:?}; manning {:?}; banks {} {:?}/{:?}; ineffective {}",
                    if p.is_none() { "same" } else { "DIFF" },
                    mine.len(),
                    r.points.len(),
                    p,
                    p.and_then(|i| mine.get(i)),
                    p.and_then(|i| r.points.get(i)),
                    m,
                    b,
                    bound[k].banks,
                    r.banks,
                    i
                );
                if !i {
                    println!(
                        "    bounding {:?}\n    run      {:?}",
                        bound[k].ineffective, r.ineffective
                    );
                }
            }
        }
    }
    println!(
        "internal sections {total}: profile {} manning {} banks {} ineffective {}",
        same[0], same[1], same[2], same[3]
    );
    Ok(())
}
