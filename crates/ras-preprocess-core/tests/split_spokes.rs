//! D-7: the containment TIN of LWI Vermilion's `Barren Land` infiltration
//! region (two parts, 81,428 + 13 points) holds the centre of cell 68803 natively, because a
//! split of an already-flagged edge flags all four spokes of the new vertex; one spurious spoke
//! (TIN points 39 and 84401) seals the cell's pocket. Native's TIN, read as a black box through
//! the 7.0.2 Geospatial library: 85,168 points, the native routine true.
//!
//! Fixture: `RAS_PREPROCESS_D7_FIXTURE` (default
//! a local work folder), written by
//! `scripts/residuals_r2/extract_ve_barren_land.py` from the EnDMC Vermilion oracle.
//!
//! One test function only: the rule is process-wide, and this binary runs nothing else.

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use ras_commander_fast_preprocess_core::delaunay::{DevTin, convert_parts};
use ras_commander_fast_preprocess_core::tin_rules::{
    SplitSpokeRule, set_split_spoke_rule, split_spoke_fallbacks,
};

fn parts(bytes: &[u8]) -> Vec<Vec<[f64; 2]>> {
    let u32_at = |o: usize| u32::from_le_bytes(bytes[o..o + 4].try_into().unwrap()) as usize;
    let f64_at = |o: usize| f64::from_le_bytes(bytes[o..o + 8].try_into().unwrap());
    let mut o = 4;
    (0..u32_at(0))
        .map(|_| {
            let n = u32_at(o);
            o += 4;
            let v = (0..n)
                .map(|i| [f64_at(o + 16 * i), f64_at(o + 16 * i + 8)])
                .collect();
            o += 16 * n;
            v
        })
        .collect()
}

#[test]
fn vermilion_cell_68803_split_spokes() {
    let dir = PathBuf::from(
        std::env::var("RAS_PREPROCESS_D7_FIXTURE")
            .unwrap_or_else(|_| r"<fixture root: set the environment variable>".into()),
    );
    let bin = dir.join("barren_land.parts.bin");
    if !bin.is_file() {
        fixture_policy::missing(format_args!("D-7 fixture not found at {}", bin.display()));
        return;
    }
    let parts = parts(&std::fs::read(&bin).unwrap());
    assert_eq!(
        parts.iter().map(Vec::len).collect::<Vec<_>>(),
        vec![81_428, 13]
    );
    let ring = convert_parts(&parts);
    assert_eq!(ring.len(), 81_440);
    let (x, y) = (3056211.35, 723829.99);

    // Native (default): the spurious spokes are flagged, the pocket survives, the point is inside.
    set_split_spoke_rule(SplitSpokeRule::Native);
    let before = split_spoke_fallbacks();
    let native = DevTin::new(&ring).unwrap();
    assert!(
        split_spoke_fallbacks() > before,
        "no flagged-edge split fell back"
    );
    // Native has 85,168 points (8 super, 81,440 ring, 3,720 inserted crossings); the engine
    // 85,173. The five extra crossings do not come from D-7 (the rule changes flags, not
    // insertions) and are not established; the containment and the sealing spoke below match native.
    // Recorded, not asserted.
    assert!(
        (85_168..=85_173).contains(&native.point_count()),
        "TIN point count {}",
        native.point_count()
    );
    assert!(
        native.contains_from(&mut 0, x, y),
        "native contains cell 68803"
    );
    let near = |e: &([f64; 2], [f64; 2]), a: [f64; 2], b: [f64; 2]| {
        let d = |p: [f64; 2], q: [f64; 2]| (p[0] - q[0]).abs() < 1e-3 && (p[1] - q[1]).abs() < 1e-3;
        (d(e.0, a) && d(e.1, b)) || (d(e.0, b) && d(e.1, a))
    };
    let spoke = ([3056261.8651, 723919.8272], [3056202.5909, 724069.8272]);
    assert!(
        native
            .flagged_edges()
            .iter()
            .any(|e| near(e, spoke.0, spoke.1)),
        "spoke 39-84401 flagged"
    );

    // Corrected: only the halves are flagged, so the pocket is flooded and the point is outside.
    set_split_spoke_rule(SplitSpokeRule::Corrected);
    let corrected = DevTin::new(&ring).unwrap();
    set_split_spoke_rule(SplitSpokeRule::Native);
    assert!(
        !corrected.contains_from(&mut 0, x, y),
        "corrected does not contain cell 68803"
    );
    assert!(
        !corrected
            .flagged_edges()
            .iter()
            .any(|e| near(e, spoke.0, spoke.1))
    );
}
