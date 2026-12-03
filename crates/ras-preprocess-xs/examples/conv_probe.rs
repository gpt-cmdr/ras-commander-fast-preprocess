//! B1 probe: the energy-to-stage conversion's first trial T - hv at one
//! target energy, for several velocity-head readings. Args: g.hdf, friction
//! (1 to 4), Q, target (decimal), bridge name part.
use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::bridge::{
    FORCED_ACTIVE, FORCED_RELEASED, Friction, read_bridges,
};

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let hdf = GeometryHdf::open(&a[1])?;
    let friction = match a[2].as_str() {
        "2" => Friction::AverageSlope,
        "3" => Friction::GeometricMean,
        "4" => Friction::HarmonicMean,
        _ => Friction::AverageConveyance,
    };
    let name = a.get(5).map_or("Kentwood", String::as_str);
    let name = if name == "-" { "Kentwood" } else { name };
    let (_, bridge) = read_bridges(&hdf, friction)?
        .into_iter()
        .find(|(id, _)| id.contains(name))
        .unwrap();
    let mut bridge = bridge?;
    bridge.set_friction(friction);
    let q: f32 = a[3].parse()?;
    let t: f32 = a[4].parse()?;
    let mut e = bridge.energy_solver(false)?;
    let table = e.path_velocity_head(3, t, q)?;
    let exact = e.exact_energy(3, t, q)? - t;
    let act = e.exact_energy_in_state(3, t, FORCED_ACTIVE, q)? - t;
    let rel = e.exact_energy_in_state(3, t, FORCED_RELEASED, q)? - t;
    for (label, hv) in [
        ("table", table),
        ("exact", exact),
        ("active", act),
        ("released", rel),
    ] {
        let z = t - hv;
        println!(
            "{label}: hv {hv} z {z} ({:#x}) E {}",
            z.to_bits(),
            e.exact_energy(3, z, q)?
        );
    }
    let c = e.critical(3, q);
    println!("critical {c:?}");
    for k in 0..4 {
        println!(
            "section {k} critical {:?} active {:?} released {:?}",
            e.critical(k, q),
            e.critical_in_state(k, q, FORCED_ACTIVE, false),
            e.critical_in_state(k, q, FORCED_RELEASED, false)
        );
    }
    for entry in a.iter().skip(6).map(|v| v.parse::<f32>().unwrap()) {
        let r = ras_commander_fast_preprocess_xs::bridge::pressure::energy_root(
            t,
            entry,
            table,
            (c.stage, c.energy),
            None,
            |z| e.exact_energy(3, z, q).unwrap_or(f32::NAN),
        );
        println!("entry {entry}: {r:?}");
    }
    if let Ok(want) = std::env::var("WANT") {
        let want: f32 = want.parse()?;
        let mut z = 214.0f32;
        while z < t + 0.5 {
            let r = ras_commander_fast_preprocess_xs::bridge::pressure::energy_root(
                t,
                z,
                table,
                (c.stage, c.energy),
                None,
                |s| e.exact_energy(3, s, q).unwrap_or(f32::NAN),
            );
            if r.as_ref().is_some_and(|r| r.0 == want) {
                println!("hit entry {z}: {r:?}");
            }
            z += 0.0002;
        }
    }
    Ok(())
}
