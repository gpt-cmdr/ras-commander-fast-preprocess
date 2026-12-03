//! Bitwise parity of the cross-section tables with native HEC-RAS 7.0.2.
//!
//! Every value the kernel computes must equal the native fixture bit for bit.
//! Sections, cells and junctions the kernel refuses are counted, and the
//! counts are pinned so that coverage cannot shrink silently. The fixtures
//! were produced on an AVX2/FMA host, so the tests select the `l9` power body.
//!
//! Each `XSEC Info` row is compared, including the auxiliary rows of inline
//! structures, every reach cell in `Cell Info` order (split at inline
//! structures), every junction cell, every flow-distribution row and the
//! computed `XSEC Properties` of every section whose HTAB is computed.
//!
//! The D1 fixtures live under `RAS_PREPROCESS_XS_FIXTURES` (default
//! a local work folder); the inline, lidded, pilot and
//! end-wall fixtures are the S2 fixtures under `RAS_PREPROCESS_S2_FIXTURES`
//! (default a local work folder).

#[path = "../../../test-support/fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

use anyhow::{Context, Result};
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use ras_commander_fast_preprocess_xs::{
    PROPERTY_TABLES, PilotLag, PowerBody, SliceEvaluator, VALUE_COLUMNS, XSEC_PROPERTIES,
    cell_pair_rows, cross_section_rows, downstream_cell_values, float_properties, htab_sections,
    junction_cell_rows, junction_layouts, pilot_rows, reach_cell_pairs, read_geometry,
    set_power_body, storage_properties,
};

const FLOW_DISTRIBUTION: &str = "Geometry/Cross Sections/Flow Distribution";
const SLICE_DATASETS: [&str; 6] = [
    "Area",
    "Conveyance",
    "Flow Normalized Velocity Factor",
    "Flow Normalized Shear Factor",
    "Top Width",
    "Wetted Perimeter",
];

/// Counts of refused items for one fixture, and of computed items that
/// differ from native (0 everywhere except the pinned known differences).
#[derive(Debug, Default, PartialEq, Eq)]
struct Outcome {
    sections: usize,
    /// Inline auxiliary `XSEC Info` rows refused.
    auxiliary: usize,
    cells: usize,
    junctions: usize,
    slice_sections: usize,
    /// Computed sections, cells, junctions or slice sections with any
    /// element unequal to native.
    differing: usize,
}

fn root(var: &str, default: &str) -> PathBuf {
    std::env::var_os(var)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(default))
}

fn d1() -> PathBuf {
    root(
        "RAS_PREPROCESS_XS_FIXTURES",
        r"<fixture root: set the environment variable>",
    )
}

fn s2() -> PathBuf {
    root(
        "RAS_PREPROCESS_S2_FIXTURES",
        r"<fixture root: set the environment variable>",
    )
}

fn read_f32(hdf: &GeometryHdf, path: &str) -> Result<(Vec<f32>, usize)> {
    let ds = hdf.file().dataset(path)?;
    let width = ds.shape().get(1).copied().unwrap_or(1) as usize;
    Ok((ds.read_array::<f32>()?.into_raw_vec_and_offset().0, width))
}

fn read_i32(hdf: &GeometryHdf, path: &str) -> Result<Vec<i32>> {
    Ok(hdf
        .file()
        .dataset(path)?
        .read_array::<i32>()?
        .into_raw_vec_and_offset()
        .0)
}

fn same_bits(actual: &[f32], expected: &[f32]) -> bool {
    actual.len() == expected.len()
        && actual
            .iter()
            .zip(expected)
            .all(|(a, b)| a.to_bits() == b.to_bits())
}

/// Packed rows of one item, or `None` when the stored range is invalid.
fn stored(values: &[f32], start: i32, count: i32, width: usize) -> Option<&[f32]> {
    let (start, count) = (usize::try_from(start).ok()?, usize::try_from(count).ok()?);
    values.get(start * width..(start + count) * width)
}

fn check(dir: PathBuf, geometry_name: &str, text_name: Option<&str>) -> Result<Option<Outcome>> {
    set_power_body(PowerBody::L9);
    let path = dir.join(geometry_name);
    if !path.is_file() {
        fixture_policy::missing(format_args!("cross-section HTAB {}", path.display()));
        return Ok(None);
    }
    let hdf = GeometryHdf::open(&path)?;
    let geometry = read_geometry(&hdf)?;
    let mut out = Outcome::default();
    let n = geometry.sections.len();

    // XSEC Value, including the inline auxiliary rows, and the DS Cell column.
    let info = read_i32(&hdf, &format!("{PROPERTY_TABLES}/XSEC Info"))?;
    let (values, _) = read_f32(&hdf, &format!("{PROPERTY_TABLES}/XSEC Value"))?;
    let htab = htab_sections(&geometry);
    assert_eq!(htab.len(), info.len() / 3, "XSEC Info rows");
    let mut computed = vec![false; n];
    for (index, (section, record)) in htab.iter().zip(info.chunks_exact(3)).enumerate() {
        let Ok(rows) = cross_section_rows(section) else {
            if index < n {
                out.sections += 1;
            } else {
                out.auxiliary += 1;
            }
            continue;
        };
        if index < n {
            computed[index] = true;
        }
        let flat: Vec<f32> = rows.iter().flatten().copied().collect();
        let native = stored(&values, record[0], record[1], VALUE_COLUMNS);
        if !native.is_some_and(|native| same_bits(&flat, native)) {
            out.differing += 1;
        }
    }
    let downstream: Vec<_> = info.chunks_exact(3).map(|r| r[2]).collect();
    assert_eq!(downstream_cell_values(&geometry), downstream, "DS Cell");

    // Reach cells in `Cell Info` order, split at inline structures.
    let cell_info = read_i32(&hdf, &format!("{PROPERTY_TABLES}/Cell Info"))?;
    let (cell_values, _) = read_f32(&hdf, &format!("{PROPERTY_TABLES}/Cell Value"))?;
    let pairs = reach_cell_pairs(&geometry);
    assert_eq!(pairs.len(), cell_info.len() / 2, "Cell Info rows");
    for (pair, record) in pairs.iter().zip(cell_info.chunks_exact(2)) {
        let Ok(rows) = cell_pair_rows(pair) else {
            out.cells += 1;
            continue;
        };
        let flat: Vec<f32> = rows.iter().flatten().copied().collect();
        if !stored(&cell_values, record[0], record[1], 3).is_some_and(|n| same_bits(&flat, n)) {
            out.differing += 1;
        }
    }

    // Junction cells, in the plain-text endpoint order.
    if let Some(text_name) = text_name.filter(|_| !geometry.junctions.is_empty()) {
        let text_path = dir.join(text_name);
        if !text_path.is_file() {
            fixture_policy::missing(format_args!("text geometry {}", text_path.display()));
        } else {
            let layouts = junction_layouts(&std::fs::read_to_string(&text_path)?)?;
            let info = read_i32(&hdf, &format!("{PROPERTY_TABLES}/Junction Cell Info"))?;
            let (values, _) = read_f32(&hdf, &format!("{PROPERTY_TABLES}/Junction Cell Value"))?;
            for (name, record) in geometry.junctions.iter().zip(info.chunks_exact(2)) {
                let layout = layouts
                    .iter()
                    .find(|layout| &layout.name == name)
                    .with_context(|| format!("junction {name} missing from text"))?;
                let Ok(rows) = junction_cell_rows(&geometry, layout) else {
                    out.junctions += 1;
                    continue;
                };
                let flat: Vec<f32> = rows.iter().flatten().copied().collect();
                if !stored(&values, record[0], record[1], 3).is_some_and(|n| same_bits(&flat, n)) {
                    out.differing += 1;
                }
            }
        }
    }

    // Flow-distribution slices and wet station limits.
    let flow_info = read_i32(&hdf, &format!("{FLOW_DISTRIBUTION}/Info"))?;
    let (water, _) = read_f32(&hdf, &format!("{FLOW_DISTRIBUTION}/Water Surface"))?;
    let slices = SLICE_DATASETS
        .iter()
        .map(|name| read_f32(&hdf, &format!("{FLOW_DISTRIBUTION}/{name}")))
        .collect::<Result<Vec<_>>>()?;
    for (section, record) in geometry.sections.iter().zip(flow_info.chunks_exact(3)) {
        let Ok(grid) = ras_commander_fast_preprocess_xs::flow_grid(section) else {
            out.slice_sections += 1;
            continue;
        };
        let Ok(rows) = SliceEvaluator::new(section).and_then(|e| e.rows(&grid[1..])) else {
            out.slice_sections += 1;
            continue;
        };
        let start = usize::try_from(record[0])?;
        let mut equal = rows.len() == usize::try_from(record[1])?;
        for (row_index, row) in rows.iter().enumerate() {
            if !equal {
                break;
            }
            let k = start + row_index;
            equal &= same_bits(&row.water_surface, &water[k * 3..k * 3 + 3]);
            let outputs = [
                &row.area,
                &row.conveyance,
                &row.velocity_factor,
                &row.shear_factor,
                &row.top_width,
                &row.wetted_perimeter,
            ];
            for ((values, width), output) in slices.iter().zip(outputs) {
                let padded: Vec<f32> = output
                    .iter()
                    .copied()
                    .chain(std::iter::repeat(0.0))
                    .take(*width)
                    .collect();
                equal &= same_bits(&padded, &values[k * width..(k + 1) * width]);
            }
        }
        if !equal {
            out.differing += 1;
        }
    }

    // Section properties of every section whose HTAB is computed.
    let mut properties: Vec<(&str, Vec<f32>)> = float_properties(&geometry.sections).into();
    let storage: Vec<_> = geometry.sections.iter().map(storage_properties).collect();
    properties.push((
        "ELV",
        storage
            .iter()
            .map(|s| s.map_or(f32::NAN, |v| v[0]))
            .collect(),
    ));
    properties.push((
        "Z_OB_Store",
        storage
            .iter()
            .map(|s| s.map_or(f32::NAN, |v| v[1]))
            .collect(),
    ));
    for (name, values) in properties {
        let (native, _) = read_f32(&hdf, &format!("{XSEC_PROPERTIES}/{name}"))?;
        let unequal = computed
            .iter()
            .zip(values.iter().zip(&native))
            .filter(|(computed, (a, b))| **computed && a.to_bits() != b.to_bits())
            .count();
        out.differing += unequal;
    }
    Ok(Some(out))
}

fn expect(dir: PathBuf, geometry: &str, text: Option<&str>, expected: Outcome) -> Result<()> {
    let label = dir.join(geometry).display().to_string();
    if let Some(outcome) = check(dir, geometry, text)? {
        assert_eq!(outcome, expected, "{label}");
    }
    Ok(())
}

#[test]
fn bald_eagle_tables_are_bitwise() -> Result<()> {
    // Every table is computed, including the 41 leveed sections' slices.
    expect(
        d1().join("eagle"),
        "BaldEagle.g01.hdf",
        None,
        Outcome::default(),
    )
}

#[test]
fn junction_tables_are_bitwise() -> Result<()> {
    // Every table is computed, including the slices of the three sections
    // with repeated or missing Manning's n stations.
    expect(
        d1().join("junction"),
        "JunctionHydraulics.g01.hdf",
        Some("JunctionHydraulics.g01"),
        Outcome::default(),
    )
}

#[test]
fn beaver_creek_tables_are_bitwise() -> Result<()> {
    // Every table is computed, including river station 5.13, where a permanent
    // ineffective block meets a levee.
    expect(
        d1().join("bridge"),
        "beaver.g01.hdf",
        None,
        Outcome::default(),
    )
}

#[test]
fn beaver_creek_obstruction_tables_are_bitwise() -> Result<()> {
    expect(
        d1().join("obstruction"),
        "beaver.g01.hdf",
        None,
        Outcome::default(),
    )
}

#[test]
fn west_fork_tables_are_bitwise() -> Result<()> {
    // All 1,808 sections, including the 251 with permanent ineffective blocks,
    // and every reach cell are computed. Reach cell 172 starts its second wet
    // run at the walker's retried start (1057.401) after an entering crossing
    // clamps onto the exit on the vertical face at 1057.4.
    expect(
        d1().join("westfork"),
        "WF_WestForkCalcasieu.g01.hdf",
        Some("WF_WestForkCalcasieu.g01"),
        Outcome::default(),
    )
}

#[test]
fn round3_constructed_tables_are_bitwise() -> Result<()> {
    // The round-3 constructed Junction Hydraulics g03: faces on a bank and on a
    // slice station, end and face levees, a first-point levee with a dry right
    // end, abutting blocks and `DS Cell` −2.
    expect(
        d1().join("xs-round3-constructed"),
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
        Outcome::default(),
    )
}

#[test]
fn round4_constructed_tables_are_bitwise() -> Result<()> {
    // The round-4 constructed geometry: a left levee on a face, a zero-width
    // left overbank, first-point levees with a wet right end, an inactive last
    // interval after an over-crest one, a blank nonpermanent crest, blocks out
    // of station order in the text and an interior run start on a face.
    expect(
        d1().join("xs-round4-constructed"),
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
        Outcome::default(),
    )
}

#[test]
fn round5_constructed_tables_are_bitwise() -> Result<()> {
    // Round 5, section 6: levees on faces whose channel-side point is the top
    // (Upper 100, Left Branch 96), a face start below the mid-height with a
    // wet far side (Lower 5), a zero-width right overbank with a rising face
    // (Upper 99) and, in `proj5c`, a blank crest kept out of the cell range
    // under an honoured HTAB request to 109.9 (Right Branch 8).
    for run in ["proj5", "proj5c"] {
        expect(
            d1().join("xs-round5-constructed").join(run),
            "JunctionHydraulics.g03.hdf",
            Some("JunctionHydraulics.g03"),
            Outcome::default(),
        )?;
    }
    Ok(())
}

#[test]
fn round6_zmn_tables_are_bitwise() -> Result<()> {
    // Round 6, section 5 (`zmn6`): one block over the thalweg of Right Branch
    // 10 to 7. Crests above the bed exclude the block from `ZMN` (permanent
    // or not); crests below the whole bed are ignored. Right Branch 7's start
    // below the bed takes the Ras.exe defaults, and its first row, wet only
    // over the overtopped permanent block, keeps the ±1e38 wet limits.
    expect(
        d1().join("xs-round6-constructed").join("zmn6"),
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
        Outcome::default(),
    )
}

// Inline structures: each adds an auxiliary `XSEC Info`
// row (102 rows) and splits its reach cell in two, with half of the upstream
// section's lengths.

#[test]
fn overflow_inline_tables_are_bitwise() -> Result<()> {
    // A flat weir over the channel: crossings through the 8-character text.
    for (case, geometry) in [
        ("overflow-g01", "Overflow.g01.hdf"),
        ("overflow-g02", "Overflow.g02.hdf"),
    ] {
        expect(s2().join(case), geometry, None, Outcome::default())?;
    }
    Ok(())
}

#[test]
fn nittany_inline_tables_are_bitwise() -> Result<()> {
    // Inline_3Gates and the three Rule Operations plans. The bounding sections
    // 41.76 and 41.74 keep their lowest points inside ineffective blocks, so
    // `ZMN` and the grid start come from the effective minimum; RulePoolAndLat
    // raises the upstream section's start to 85.53287.
    for (case, geometry) in [
        ("inline", "Inline_3Gates.g01.hdf"),
        ("rulepoolandlat", "RulePoolAndLat.g01.hdf"),
        ("ruleandtimeseries", "RuleAndTimeSeries.g01.hdf"),
        ("ruletimeofday", "RuleTimeofDay.g01.hdf"),
    ] {
        expect(s2().join(case), geometry, None, Outcome::default())?;
    }
    Ok(())
}

#[test]
fn dam_breaching_inline_tables_are_bitwise() -> Result<()> {
    // A 46-point merged profile; the halved upstream lengths (not the weir
    // distance or width) weight both split cells.
    expect(
        s2().join("dam-g03"),
        "BaldEagleDamBrk.g03.hdf",
        None,
        Outcome::default(),
    )
}

#[test]
fn hager_end_wall_tables_are_bitwise() -> Result<()> {
    // Banks on vertical end walls: the HTAB start through
    // the `.x##` text (2.39, not 2.3899999) and empty zero-width overbanks
    // (`Z_OB_Store` 3.4e38).
    expect(
        s2().join("hager-g02"),
        "HagerLatWeir.g02.hdf",
        None,
        Outcome::default(),
    )
}

#[test]
fn orleans_lidded_tables_are_bitwise() -> Result<()> {
    // Round 6, section 1: all 284 lidded (closed-conduit) sections with the
    // Preissmann slot, their 21,025 slices, the 274 reach cells and five
    // junctions that touch them, the inline auxiliary table, the two split
    // cells with their +inf terminal surface areas and the 51 open sections.
    expect(
        s2().join("orleans"),
        "OrleansEx.g04.hdf",
        Some("OrleansEx.g04"),
        Outcome::default(),
    )
}

#[test]
fn round6_lid_tables_are_bitwise_or_refused() -> Result<()> {
    // Round 6, 1.8 (`lid6`): Left Branch 97 (a closed box without the slot:
    // the authored grid, the lid still subtracted) and Left Branch 96 (the
    // box with three zones and the slot) are bitwise. Left Branch 95 and
    // Right Branch 10 (partial lids) and Left Branch 94 (a ground hump
    // touching the soffit) are refused, with the three reach cells and two
    // junctions that touch them.
    expect(
        d1().join("xs-round6-constructed").join("lid6"),
        "JunctionHydraulics.g03.hdf",
        Some("JunctionHydraulics.g03"),
        Outcome {
            sections: 3,
            auxiliary: 0,
            cells: 3,
            junctions: 2,
            slice_sections: 3,
            differing: 0,
        },
    )
}

#[test]
fn canal_pilot_tables_are_bitwise() -> Result<()> {
    // All 775 sections, including the 66 pilot sections
    //
    //
    // both inline
    // auxiliary tables and their split cells, the outer crossings on
    // authored segments (600049, 600500, 600214) and the station-0 slice cut
    // of the 23 sections that start left of 0.
    expect(
        s2().join("canal"),
        "Canal.g01.hdf",
        Some("Canal.g01"),
        Outcome::default(),
    )
}

#[test]
fn mannings_calibration_differences_are_pinned() -> Result<()> {
    // Obstruction layouts are refused. Both inline auxiliary tables (485 and
    // 489 merged points, vertical weir walls) and their split cells are
    // bitwise, and so is everything computed: `Z_OB_Store` on the levee
    // profile,
    // Lower Miss. 880 row 52 (the isolated point that is the last wet point
    // inside the right levee is dry) and the slices of the 72 Upper Miss
    // sections that start left of station 0 (the station-0 cut, measured).
    // The geometry is refused as a whole (obstructions, storage areas).
    expect(
        s2().join("mannings"),
        "Manning'snCalibra.g01.hdf",
        Some("Manning'snCalibra.g01"),
        Outcome {
            sections: 6,
            auxiliary: 0,
            cells: 12,
            junctions: 0,
            slice_sections: 6,
            differing: 0,
        },
    )
}

#[test]
fn canal_pilot_rows_lag_one_row() -> Result<()> {
    // Round 5, section 4 and round 6, section 2: `Top of Pilot Channel` =
    // bed minimum + 0.01 and `ZMN` = the pilot invert on all 66 pilot
    // sections. The elevation column is the ordinary grid plus one step; row
    // 1 holds the values at the pilot top and row k ≥ 2 those at the
    // elevation of row k − 1, each with the slot added. Every element of
    // every row is bitwise with the native lag; the opt-in correction, which
    // evaluates each row at its own elevation, changes the rows.
    set_power_body(PowerBody::L9);
    let path = s2().join("canal").join("Canal.g01.hdf");
    if !path.is_file() {
        fixture_policy::missing(format_args!("pilot channels {}", path.display()));
        return Ok(());
    }
    let hdf = GeometryHdf::open(&path)?;
    let geometry = read_geometry(&hdf)?;
    let info = read_i32(&hdf, &format!("{PROPERTY_TABLES}/XSEC Info"))?;
    let (values, _) = read_f32(&hdf, &format!("{PROPERTY_TABLES}/XSEC Value"))?;
    let properties = float_properties(&geometry.sections);
    let property = |name: &str| -> Result<(Vec<f32>, Vec<f32>)> {
        let ours = properties
            .iter()
            .find(|(n, _)| *n == name)
            .map(|(_, v)| v.clone())
            .context("property")?;
        Ok((
            ours,
            read_f32(&hdf, &format!("{XSEC_PROPERTIES}/{name}"))?.0,
        ))
    };
    let (zmn, native_zmn) = property("ZMN")?;
    let (top, native_top) = property("Top of Pilot Channel")?;
    let mut pilots = 0;
    let mut compared = 0usize;
    let mut corrected_differ = 0;
    for (index, (section, record)) in geometry
        .sections
        .iter()
        .zip(info.chunks_exact(3))
        .enumerate()
    {
        assert_eq!(
            zmn[index].to_bits(),
            native_zmn[index].to_bits(),
            "{} ZMN",
            section.id
        );
        assert_eq!(
            top[index].to_bits(),
            native_top[index].to_bits(),
            "{} top",
            section.id
        );
        if section.pilot.is_none() {
            continue;
        }
        pilots += 1;
        let rows = pilot_rows(section, PilotLag::Native)?;
        let native = stored(&values, record[0], record[1], VALUE_COLUMNS).context("rows")?;
        let flat: Vec<f32> = rows.rows.iter().flatten().copied().collect();
        assert!(same_bits(&flat, native), "{}", section.id);
        compared += flat.len();
        let corrected = pilot_rows(section, PilotLag::Corrected)?;
        assert_eq!(corrected.rows.len(), rows.rows.len());
        let flat: Vec<f32> = corrected.rows.iter().flatten().copied().collect();
        corrected_differ += usize::from(!same_bits(&flat, native));
    }
    assert_eq!(pilots, 66);
    assert!(compared > 150_000, "{compared}");
    assert_eq!(corrected_differ, 66);
    Ok(())
}
