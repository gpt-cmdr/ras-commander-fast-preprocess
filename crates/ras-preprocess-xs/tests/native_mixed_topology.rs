#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use anyhow::Result;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    compare_topology, compile_topology_unchecked, read_topology_input, topology_refusals,
};

#[test]
fn direct_mesh_reach_topology_matches_native_in_both_directions() -> Result<()> {
    let root = std::env::var_os("RAS_PREPROCESS_BALD_EAGLE_MIXED")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("<set RAS_PREPROCESS_BALD_EAGLE_MIXED>"));
    for (case, geometry) in [("g08-2", "g08"), ("g10-2", "g10")] {
        let dir = root.join(case).join("p0");
        let path = dir.join(format!("BaldEagleDamBrk.{geometry}.hdf"));
        if !path.is_file() {
            fixture_policy::missing(format_args!("mixed topology {}", path.display()));
            continue;
        }
        let hdf = GeometryHdf::open(&path)?;
        let text = std::fs::read_to_string(path.with_extension(""))?;
        let input = read_topology_input(&hdf, Some(&text))?;
        assert!(
            topology_refusals(&input, &[])
                .iter()
                .any(|reason| reason.contains("2D flow-area endpoint topology")),
            "{geometry} remains behind the production qualification guard"
        );
        let topology = compile_topology_unchecked(&input, &[])?;
        let results = compare_topology(&hdf, &topology)?;
        assert!(!results.is_empty());
        for (product, outcome) in results {
            assert_eq!(outcome, "bitwise", "{geometry}: {product}");
        }
    }
    Ok(())
}
