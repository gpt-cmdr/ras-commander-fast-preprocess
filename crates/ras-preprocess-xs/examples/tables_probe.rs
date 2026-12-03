//! Whole-geometry `tables` outcome: `tables_probe HDF [TEXT]`. Prints
//! `computed` with the count of unequal stored elements per dataset, or the
//! refusal reasons grouped by reason.
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PowerBody, Refused, Values, junction_layouts, read_geometry, set_power_body, tables,
};

fn main() -> anyhow::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    set_power_body(PowerBody::L9);
    let hdf = GeometryHdf::open(&args[1])?;
    let geometry = read_geometry(&hdf)?;
    let layouts = match args.get(2) {
        Some(text) if !geometry.junctions.is_empty() => {
            Some(junction_layouts(&std::fs::read_to_string(text)?)?)
        }
        _ => None,
    };
    match tables(&geometry, layouts.as_deref()) {
        Ok(t) => {
            let mut bad = 0usize;
            for table in &t.datasets {
                let ds = hdf.file().dataset(&table.path)?;
                let shape: Vec<usize> = ds.shape().iter().map(|&n| n as usize).collect();
                let unequal = match &table.values {
                    _ if shape != table.shape => usize::MAX,
                    Values::F32(v) => {
                        let native = ds.read_array::<f32>()?.into_raw_vec_and_offset().0;
                        v.iter()
                            .zip(&native)
                            .filter(|(a, b)| a.to_bits() != b.to_bits())
                            .count()
                    }
                    Values::I32(v) => {
                        let native = ds.read_array::<i32>()?.into_raw_vec_and_offset().0;
                        v.iter().zip(&native).filter(|(a, b)| a != b).count()
                    }
                };
                if unequal > 0 {
                    bad += 1;
                    println!("  {} unequal {unequal}", table.path);
                }
            }
            println!("computed: {} datasets, {bad} differ", t.datasets.len());
        }
        Err(e) => {
            let refused = e.downcast_ref::<Refused>().expect("Refused");
            let mut groups = std::collections::BTreeMap::<String, usize>::new();
            for r in &refused.reasons {
                let key = r.rsplit(": ").next().unwrap_or(r).to_owned();
                *groups.entry(key).or_default() += 1;
            }
            println!("refused: {} reasons {groups:?}", refused.reasons.len());
        }
    }
    Ok(())
}
