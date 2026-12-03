//! B1 probe: one bridge solve with a seeded stage carry and the trial trace.
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{Friction, read_bridges};

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&args[1])?;
    let pick = std::env::var("B1_BRIDGE").unwrap_or_default();
    let index = read_bridges(&hdf, Friction::AverageConveyance)?
        .iter()
        .position(|(id, _)| id.contains(&pick))
        .unwrap();
    let (_, bridge0) = read_bridges(&hdf, Friction::AverageConveyance)?.remove(index);
    let name = bridge0?.id.clone();
    let values = hdf
        .file()
        .dataset(&format!(
            "Geometry/Structures/Property Tables/{name}/Values"
        ))?
        .read_array::<f32>()?
        .into_raw_vec_and_offset()
        .0;
    let info = hdf
        .file()
        .dataset(&format!("Geometry/Structures/Property Tables/{name}/Info"))?
        .read_array::<i32>()?
        .into_raw_vec_and_offset()
        .0;
    let native: Vec<[f32; 2]> = values[2..2 * (info[1] as usize - 1)]
        .chunks_exact(2)
        .map(|p| [p[0], p[1]])
        .collect();
    let flows: Vec<f32> = if args[2] == "all" {
        native.iter().map(|p| p[0]).collect()
    } else {
        args[2].split(',').map(|v| v.parse().unwrap()).collect()
    };
    let verbose = std::env::var("B1_TRACE").is_ok();
    let seed: Option<[f32; 4]> = args.get(3).filter(|s| !s.is_empty()).map(|s| {
        let v: Vec<f32> = s.split(',').map(|v| v.parse().unwrap()).collect();
        [v[0], v[1], v[2], v[3]]
    });
    let opts = std::env::var("B1_OPTS").unwrap_or_default();
    let (_, bridge) = read_bridges(&hdf, Friction::AverageConveyance)?.remove(index);
    let mut bridge = bridge?;
    for o in opts.split(',').filter(|s| !s.is_empty()) {
        match o {
            "exact" => bridge.tables.enabled = false,
            "nobanks" => bridge.tables.face_banks = false,
            "nofacetop" => bridge.tables.face_top_ground = false,
            _ => panic!("{o}"),
        }
    }
    if let Ok(m) = std::env::var("B1_FRIC") {
        bridge.set_friction(match m.as_str() {
            "2" => Friction::AverageSlope,
            "3" => Friction::GeometricMean,
            "4" => Friction::HarmonicMean,
            _ => Friction::AverageConveyance,
        });
    }
    if std::env::var_os("B1_PRESSURE").is_some() {
        println!("roadway ds {:?}", bridge.high_flow.roadways[1].spans);
        let mut solver =
            ras_commander_fast_preprocess_xs::bridge::BridgeSolver::new(&bridge, false)?;
        let mut warm = None;
        let verbose = std::env::var_os("B1_TRACE").is_some();
        for q in &flows {
            let nat = native.iter().find(|p| p[0] == *q).map(|p| p[1]);
            match solver.pressure(*q, None, warm) {
                Ok(p) => {
                    println!(
                        "Q {q}: method {:?} stage {} native {:?} {} energy {} tw {} ed {} ep {} face {} veto {}",
                        p.method,
                        p.stage,
                        nat,
                        if nat == Some(p.stage) { "BITWISE" } else { "" },
                        p.energy,
                        p.tailwater,
                        p.downstream_energy,
                        p.pressure_energy,
                        p.face,
                        p.vetoed
                    );
                    if let Some(s) = &p.split {
                        if verbose {
                            for t in &s.trials {
                                println!("   {t:?}");
                            }
                        }
                        println!(
                            "   E {} Qo {} Qw {} trials {}",
                            s.energy,
                            s.opening,
                            s.weir.total,
                            s.trials.len()
                        );
                        warm = Some((s.opening, s.weir.total));
                    }
                }
                Err(e) => println!("Q {q}: {e:#}"),
            }
        }
        return Ok(());
    }
    let mut e = bridge.energy_solver(false)?;
    if let Some(t) = e.tables() {
        for (i, t) in t.iter().enumerate() {
            println!("slot {} rows {}", 4 - i, t.z.len());
        }
    }
    if std::env::var_os("B1_DUMP").is_some() {
        for (i, t) in e.tables().unwrap().iter().enumerate() {
            for j in 0..t.z.len() {
                let (a, k) = (t.area[j], t.conveyance[j]);
                println!(
                    "dump {} {:08x} {:08x} {:08x} {:08x} {:08x} {:08x} {:08x} {:08x}",
                    4 - i,
                    t.z[j].to_bits(),
                    a[0].to_bits(),
                    a[1].to_bits(),
                    a[2].to_bits(),
                    k[0].to_bits(),
                    k[1].to_bits(),
                    k[2].to_bits(),
                    t.width[j].to_bits()
                );
            }
        }
        return Ok(());
    }
    if let Ok(list) = std::env::var("B1_LOOK") {
        let slot: usize = std::env::var("B1_SLOT").unwrap().parse().unwrap();
        let t = &e.tables().unwrap()[4 - slot];
        for z in list.split(',') {
            let z: f32 = z.parse().unwrap();
            let (a, k, w) = t.lookup(z).unwrap();
            println!(
                "{z} A {} K {} T {w}",
                (a[1] + a[0]) + a[2],
                (k[1] + k[0]) + k[2]
            );
        }
        return Ok(());
    }
    if let Ok(z) = std::env::var("B1_ROWS") {
        let z: f32 = z.parse().unwrap();
        for (i, t) in e.tables().unwrap().iter().enumerate() {
            let k = t.z.partition_point(|&r| r < z);
            for j in k.saturating_sub(2)..(k + 2).min(t.z.len()) {
                println!(
                    "slot {} row {j} z {} A {:?} K {:?}",
                    4 - i,
                    t.z[j],
                    t.area[j],
                    t.conveyance[j]
                );
            }
            println!("slot {} lookup {:?}", 4 - i, t.lookup(z));
        }
        println!("pier ds {:?} us {:?}", e.pier_area(0, z), e.pier_area(1, z));
        return Ok(());
    }
    if let Ok(n) = std::env::var("B1_R1") {
        let n: i32 = n.parse().unwrap();
        let q = flows[0];
        let nat = native.iter().find(|p| p[0] == q).map(|p| p[1]).unwrap();
        let s = seed.unwrap();
        let base = [s[1] - s[0], s[2] - s[1], s[3] - s[2]];
        let which: usize = std::env::var("B1_WHICH")
            .map(|v| v.parse().unwrap())
            .unwrap_or(0);
        let (lo, hi): (f32, f32) = (
            std::env::var("B1_LO").unwrap().parse().unwrap(),
            std::env::var("B1_HI").unwrap().parse().unwrap(),
        );
        let mut last = None;
        for i in 0..=n {
            let mut r = base;
            r[which] = lo + (hi - lo) * i as f32 / n as f32;
            e.seed_previous(Some([0.0, r[0], r[0] + r[1], r[0] + r[1] + r[2]]));
            let st = e.solve(q, None).map(|p| p.stages).ok();
            if st != last {
                println!(
                    "r{which} {:.5} -> {:?} {}",
                    r[which],
                    st,
                    if st.map(|s| s[3]) == Some(nat) {
                        "NATIVE"
                    } else {
                        ""
                    }
                );
                last = st;
            }
        }
        return Ok(());
    }
    if let Ok(n) = std::env::var("B1_RISES") {
        let n: i32 = n.parse().unwrap();
        let q = flows[0];
        let nat = native.iter().find(|p| p[0] == q).map(|p| p[1]).unwrap();
        let s = seed.unwrap();
        let base = [s[1] - s[0], s[2] - s[1], s[3] - s[2]];
        let span: f32 = std::env::var("B1_SPAN")
            .map(|v| v.parse().unwrap())
            .unwrap_or(0.5);
        let mut hits = 0;
        let mut finals = std::collections::BTreeMap::new();
        for i in -n..=n {
            for j in -n..=n {
                for k in -n..=n {
                    let r = [
                        base[0] + span * i as f32 / n as f32,
                        base[1] + span * j as f32 / n as f32,
                        base[2] + span * k as f32 / n as f32,
                    ];
                    e.seed_previous(Some([0.0, r[0], r[0] + r[1], r[0] + r[1] + r[2]]));
                    if let Ok(p) = e.solve(q, None) {
                        *finals.entry(p.stages[3].to_bits()).or_insert(0) += 1;
                        if p.stages[3] == nat {
                            hits += 1;
                            if hits < 10 {
                                println!("hit rises {:?} -> {:?}", r, p.stages);
                            }
                        }
                    }
                }
            }
        }
        println!("hits {hits}; distinct finals {}", finals.len());
        let mut v: Vec<_> = finals
            .iter()
            .map(|(b, c)| (f32::from_bits(*b), *c))
            .collect();
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        println!("min {:?} max {:?}", v.first(), v.last());
        return Ok(());
    }
    if let Ok(n) = std::env::var("B1_SCAN") {
        let n: i32 = n.parse().unwrap();
        let q = flows[0];
        let nat = native.iter().find(|p| p[0] == q).map(|p| p[1]).unwrap();
        let tw0 = e.start_stage(q, None)?;
        let mut tw = tw0;
        for _ in 0..n {
            tw = tw.next_down();
        }
        for i in -n..=n {
            e.seed_previous(seed);
            if let Ok(p) = e.solve(q, Some(tw)) {
                if p.stages[3] == nat {
                    println!("tw {tw} (offset {i}) -> {:?} BITWISE", p.stages);
                }
            }
            tw = tw.next_up();
        }
        println!("critical tw {tw0}");
        return Ok(());
    }
    e.seed_previous(seed);
    e.trace = Some(Vec::new());
    for q in flows {
        let r = e.solve(q, None);
        for (f, [a, c, hl]) in e.trace.as_mut().unwrap().drain(..) {
            if verbose {
                println!("  step {f} WA {a} WC {c} HL {hl}");
            }
        }
        let nat = native.iter().find(|p| p[0] == q).map(|p| p[1]);
        match r {
            Ok(p) => println!(
                "Q {q}: {:?} native {:?} {}",
                p.stages,
                nat,
                if nat == Some(p.stages[3]) {
                    "BITWISE"
                } else {
                    ""
                }
            ),
            Err(e) => {
                println!("Q {q}: {e:#}");
                break;
            }
        }
    }
    Ok(())
}
