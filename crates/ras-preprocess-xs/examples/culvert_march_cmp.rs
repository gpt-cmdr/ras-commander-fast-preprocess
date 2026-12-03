//! Probe: one group's outlet march with a given downstream state, every
//! step with bits.
//! Usage: culvert_march_cmp <geometry.hdf> <run file|-> <name> <group> <q per barrel> <E_d> <WS_d> <hv_d>
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{PowerBody, culvert::*, read_geometry, set_power_body};

fn main() -> anyhow::Result<()> {
    set_power_body(PowerBody::L9);
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let geometry = read_geometry(&hdf)?;
    let all = if a[2] == "-" {
        read_culverts_with(&hdf, &[], Some(&geometry))?
    } else {
        let run = runfile::RunFile::read(std::path::Path::new(&a[2]))?;
        read_culverts_run(&hdf, &[], Some(&geometry), Ok(Some(&run)))?
    };
    let (_, c) = all.into_iter().find(|(n, _)| n.contains(&a[3])).unwrap();
    let c = c?;
    for (k, g) in c.groups.iter().enumerate() {
        println!("group {k}: barrels {} barrel {:?}", g.barrels, g.run.barrel);
    }
    let g = &c.groups[a[4].parse::<usize>()?];
    let v = |i: usize| a[i].parse::<f32>().unwrap();
    let (q, e, ws, hv) = (v(5), v(6), v(7), v(8));
    let b = Boundary {
        stage: ws,
        energy: e,
        velocity_head: hv,
        force: DownstreamForce::UNKNOWN,
    };
    let (head, steps) = trace_march(|| g.run.outlet_head(q, b));
    let head = head?;
    for s in &steps {
        println!(
            "y {} ({:#x}) E {} ({:#x}) sf {} dx {} X {} inlet {} ({:#x})",
            s[0],
            s[0].to_bits(),
            s[1],
            s[1].to_bits(),
            s[2],
            s[3],
            s[4],
            s[5],
            s[5].to_bits()
        );
    }
    println!(
        "energy {} ({:#x}) outlet {} ({:#x}) h_e {} state {:?}",
        head.energy,
        head.energy.to_bits(),
        head.depths[0],
        head.depths[0].to_bits(),
        head.entrance_loss,
        head.state
    );
    Ok(())
}
