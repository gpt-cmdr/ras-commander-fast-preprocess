//! Probe: generate a culvert family and list mismatched curves/rows.
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, bridge::SectionHydraulics, culvert::*, read_geometry, set_power_body,
};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let only: Option<usize> = args.get(2).and_then(|s| s.parse().ok());
    let geometry = read_geometry(&hdf)?;
    // Optional third argument: the plan's run file (default: the one beside the HDF).
    let run = args
        .get(3)
        .map(|p| runfile::RunFile::read(std::path::Path::new(p)))
        .transpose()?;
    let culverts = match &run {
        Some(run) => read_culverts_run(&hdf, &[], Some(&geometry), Ok(Some(run)))?,
        None => read_culverts_with(&hdf, &[], Some(&geometry))?,
    };
    for (k, (name, c)) in culverts.into_iter().enumerate() {
        if only.is_some_and(|o| o != k) {
            continue;
        }
        let c = match c {
            Ok(c) => c,
            Err(e) => {
                println!("{k} {name}: refused {e:#}");
                continue;
            }
        };
        let native = NativeFamily::read(&hdf, &name)?;
        let find = |id: &str| geometry.sections.iter().find(|s| s.id == id).unwrap();
        let ds = SectionHydraulics::new(find(&c.downstream_section))?;
        let us = SectionHydraulics::new(find(&c.upstream_section))?;
        let t = std::time::Instant::now();
        let f = match generate_family(&c, &ds, &us) {
            Ok(f) => f,
            Err(e) => {
                println!("{k} {name}: failed {e:#}");
                continue;
            }
        };
        let el = t.elapsed();
        let same = |a: &[f32; 2], b: &[f32; 2]| {
            a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits()
        };
        let mut curves = 0;
        let mut rows = 0;
        let mut first = None;
        for (ci, (a, b)) in f.info.iter().zip(&native.info).enumerate() {
            let ra = &f.values[a[0] as usize..(a[0] + a[1]) as usize];
            let rb = &native.values[b[0] as usize..(b[0] + b[1]) as usize];
            let ok = a[1] == b[1] && ra.iter().zip(rb).all(|(x, y)| same(x, y));
            curves += ok as usize;
            if !ok && std::env::var_os("C1_ALL").is_some() {
                let i = ra
                    .iter()
                    .zip(rb)
                    .position(|(x, y)| !same(x, y))
                    .unwrap_or(ra.len().min(rb.len()));
                println!(
                    "  curve {ci} tw {} len {}/{} first {i} rust {:?} native {:?}",
                    if ci > 0 {
                        f.tailwaters[ci - 1]
                    } else {
                        f32::NAN
                    },
                    a[1],
                    b[1],
                    ra.get(i),
                    rb.get(i)
                );
            }
            if !ok && first.is_none() {
                let i = ra
                    .iter()
                    .zip(rb)
                    .position(|(x, y)| !same(x, y))
                    .unwrap_or(ra.len().min(rb.len()));
                let tw = if ci == 0 {
                    f32::NAN
                } else {
                    f.tailwaters[ci - 1]
                };
                first = Some((
                    ci,
                    i,
                    ra.get(i).copied(),
                    rb.get(i).copied(),
                    a[1],
                    b[1],
                    tw,
                ));
            }
        }
        if std::env::var_os("C1_FREE").is_some() {
            for (i, (a, b)) in f
                .values
                .iter()
                .zip(&native.values)
                .take(native.info[0][1] as usize)
                .enumerate()
            {
                if !same(a, b) {
                    println!("  free {i} rust {:?} native {:?}", a, b);
                }
            }
        }
        rows += f
            .values
            .iter()
            .zip(&native.values)
            .filter(|(a, b)| same(a, b))
            .count();
        if let Some((ci, _, Some(r), _, _, _, tw)) = first
            && std::env::var_os("C1_PROBE").is_some()
        {
            // SAFETY: single-threaded diagnostic example; no concurrent environment readers.
            unsafe { std::env::set_var("C1_DEBUG_LF", "1") };
            let p = solve_crossing(&c, &ds, &us, r[0], (ci > 0).then_some(tw))?;
            // SAFETY: single-threaded diagnostic example; no concurrent environment readers.
            unsafe { std::env::remove_var("C1_DEBUG_LF") };
            println!("probe tw {tw} {:?}", p);
            let g = &c.groups[0];
            let qb = r[0] / g.barrels as f32;
            let r2 = g.run.evaluate(qb, p.boundary, g.coefficients, None)?;
            let (o, steps) = trace_march(|| g.run.outlet_head(qb, p.boundary));
            let o = o?;
            println!(
                "  result {:?}
  outlet {:?}
  yc {} yn {} slope {} rise {}",
                r2,
                o,
                g.run.barrel.critical_depth(qb)?,
                g.run.normal_depth(qb),
                g.run.slope(),
                g.run.barrel.rise()
            );
            for s in steps.iter().take(4).chain(steps.iter().rev().take(4)) {
                println!("    {:?}", s);
            }
        }
        println!(
            "{k} {name}: curves {curves}/{} rows {rows}/{} (len {}) solves {} {:?} first {:?}",
            native.info.len(),
            native.values.len(),
            f.values.len(),
            f.point_solves,
            el,
            first
        );
    }
    Ok(())
}
