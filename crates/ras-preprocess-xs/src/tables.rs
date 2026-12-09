//! Every 1D cross-section dataset of a HEC-RAS 7.0.2 geometry, in native
//! layout, for HDF write-back.
//!
//! [`tables`] evaluates the HTAB, reach cells, junction cells, flow-distribution
//! slices and section properties of a whole geometry. It refuses the geometry
//! if any section, cell, junction or slice section is refused, so a written
//! geometry never mixes engine and native tables.

use anyhow::Result;
use rayon::prelude::*;

use crate::geometry::{INLINE_SHARED_CELL, INLINE_UNPLACED, UNKNOWN_STRUCTURE};
use crate::{
    Geometry, JunctionLayout, PROPERTY_TABLES, Section, SliceEvaluator, VALUE_COLUMNS,
    XSEC_PROPERTIES, cell_pair_rows, cross_section_rows, downstream_cell_values, float_properties,
    flow_waters, htab_sections, junction_cell_rows, reach_cell_pairs, storage_properties,
};

/// `Geometry/Cross Sections/Flow Distribution`.
pub const FLOW_DISTRIBUTION: &str = "Geometry/Cross Sections/Flow Distribution";

/// The six per-slice flow-distribution datasets.
pub const SLICE_DATASETS: [&str; 6] = [
    "Area",
    "Conveyance",
    "Flow Normalized Velocity Factor",
    "Flow Normalized Shear Factor",
    "Top Width",
    "Wetted Perimeter",
];

/// Geometry-level inputs whose effect on the 1D tables is not established.
// Storage areas and their connections are handled by the connectivity compiler (S2).
const REFUSED_GEOMETRY: [&str; 8] = [
    INLINE_UNPLACED,
    INLINE_SHARED_CELL,
    UNKNOWN_STRUCTURE,
    "mixed 1D/2D geometry",
    "pipe networks",
    "pump stations",
    "units other than US Customary",
    "cross-section ice inputs",
];

/// Stored values of one dataset.
#[derive(Clone, Debug, PartialEq)]
pub enum Values {
    F32(Vec<f32>),
    I32(Vec<i32>),
}

impl Values {
    pub fn len(&self) -> usize {
        match self {
            Self::F32(v) => v.len(),
            Self::I32(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The numpy-style dtype string of the stored values.
    pub fn dtype(&self) -> &'static str {
        match self {
            Self::F32(_) => "<f4",
            Self::I32(_) => "<i4",
        }
    }

    /// Little-endian bytes of the values.
    pub fn le_bytes(&self) -> Vec<u8> {
        match self {
            Self::F32(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
            Self::I32(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
        }
    }
}

/// One dataset in native shape.
#[derive(Clone, Debug, PartialEq)]
pub struct Table {
    /// Full HDF path below the file root.
    pub path: String,
    pub shape: Vec<usize>,
    pub values: Values,
}

/// The 1D tables of a geometry.
#[derive(Clone, Debug)]
pub struct Tables {
    pub sections: usize,
    /// Columns of the six slice datasets; `Stations` has one more.
    pub slice_width: usize,
    pub datasets: Vec<Table>,
}

impl Tables {
    pub fn get(&self, path: &str) -> Option<&Table> {
        self.datasets.iter().find(|t| t.path == path)
    }
}

/// A geometry whose 1D tables the engine does not compute.
#[derive(Debug, Clone)]
pub struct Refused {
    /// One entry per refused section, cell, junction or geometry input.
    pub reasons: Vec<String>,
}

impl std::fmt::Display for Refused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "the 1D tables of this geometry require native preprocessing ({} refused item{}): {}",
            self.reasons.len(),
            if self.reasons.len() == 1 { "" } else { "s" },
            self.reasons
                .iter()
                .take(5)
                .cloned()
                .collect::<Vec<_>>()
                .join("; ")
        )?;
        if self.reasons.len() > 5 {
            write!(f, "; ...")?;
        }
        Ok(())
    }
}

impl std::error::Error for Refused {}

/// The flow-distribution slice width of a geometry.
///
/// Native rule: the
/// largest authored slice total (`HP LOB/Chan/ROB Slices`) plus two columns
/// per ineffective-flow block of the section with the most blocks, plus four.
/// Both maxima are geometry-wide and independent. It reproduces all five
/// fixtures (23 columns with two blocks, 29 with five).
pub fn slice_width(sections: &[Section]) -> usize {
    let slices = sections
        .iter()
        .map(|s| {
            s.flow_slices
                .iter()
                .map(|&n| n.max(0) as usize)
                .sum::<usize>()
        })
        .max()
        .unwrap_or(0);
    let blocks = sections
        .iter()
        .map(|s| s.ineffective.len())
        .max()
        .unwrap_or(0);
    slices + 2 * blocks + 4
}

struct SectionTables {
    rows: Vec<[f32; VALUE_COLUMNS]>,
    boundaries: Vec<f32>,
    slices: Vec<crate::SliceRow>,
    elv: f32,
    store: f32,
}

fn section_tables(section: &Section) -> Result<SectionTables> {
    let rows = cross_section_rows(section)?;
    let evaluator = SliceEvaluator::new(section)?;
    let slices = evaluator.rows(&flow_waters(section)?)?;
    let [elv, store] = storage_properties(section)
        .ok_or_else(|| anyhow::anyhow!("{}: no storage threshold", section.id))?;
    Ok(SectionTables {
        rows,
        boundaries: evaluator.boundaries().to_vec(),
        slices,
        elv,
        store,
    })
}

fn packed<const N: usize>(parts: &[Vec<[f32; N]>]) -> (Vec<i32>, Vec<f32>) {
    let mut info = Vec::with_capacity(parts.len() * 2);
    let mut values = Vec::new();
    for part in parts {
        info.push(i32::try_from(values.len() / N).expect("row index fits in i32"));
        info.push(i32::try_from(part.len()).expect("row count fits in i32"));
        values.extend(part.iter().flatten());
    }
    (info, values)
}

/// Compute every 1D cross-section dataset of a geometry.
///
/// `junctions` gives each junction's endpoint order from the plain-text
/// geometry; it is required when the geometry has junctions. The power body
/// in effect ([`crate::set_power_body`]) applies.
pub fn tables(geometry: &Geometry, junctions: Option<&[JunctionLayout]>) -> Result<Tables> {
    assemble(geometry, junctions, false)
}

/// Assemble the cross-section tables of a mixed geometry next to its mesh tables.
pub fn tables_with_mesh(
    geometry: &Geometry,
    junctions: Option<&[JunctionLayout]>,
) -> Result<Tables> {
    assemble(geometry, junctions, true)
}

fn assemble(
    geometry: &Geometry,
    junctions: Option<&[JunctionLayout]>,
    mesh_laterals: bool,
) -> Result<Tables> {
    let mut reasons: Vec<String> = geometry
        .unsupported
        .iter()
        .filter(|u| {
            REFUSED_GEOMETRY.contains(u) && !(mesh_laterals && **u == "mixed 1D/2D geometry")
        })
        .map(|u| format!("geometry: {u}"))
        .collect();
    let sections = &geometry.sections;
    // Layouts whose native tables the kernel is known not to reproduce. The
    // diagnostic comparison still evaluates them; production never writes them.
    for section in htab_sections(geometry) {
        if let Some((code, detail)) = section.unqualified_hydraulics() {
            reasons.push(format!("{code}: {}: {detail}", section.id));
        }
    }
    let evaluated: Vec<Result<SectionTables>> = sections.par_iter().map(section_tables).collect();
    for result in &evaluated {
        if let Err(error) = result {
            reasons.push(format!("{error:#}"));
        }
    }
    // Inline auxiliary sections own an `XSEC Info` row each, after the
    // cross sections, and nothing else in the XS-keyed datasets.
    let auxiliary: Vec<Result<Vec<[f32; VALUE_COLUMNS]>>> = geometry
        .inline
        .par_iter()
        .map(|inline| cross_section_rows(&inline.section))
        .collect();
    for result in &auxiliary {
        if let Err(error) = result {
            reasons.push(format!("{error:#}"));
        }
    }
    let pairs = reach_cell_pairs(geometry);
    let cells: Vec<Result<Vec<[f32; 3]>>> = pairs
        .par_iter()
        .map(|pair| {
            cell_pair_rows(pair).map_err(|e| {
                e.context(format!(
                    "reach cell {} to {}",
                    pair.upstream.id, pair.downstream.id
                ))
            })
        })
        .collect();
    for result in &cells {
        if let Err(error) = result {
            reasons.push(format!("{error:#}"));
        }
    }
    let mut junction_rows = Vec::new();
    if !geometry.junctions.is_empty() {
        match junctions {
            None => reasons.push(
                "junctions: the plain-text geometry's junction endpoint order is required".into(),
            ),
            Some(layouts) => {
                for name in &geometry.junctions {
                    match layouts.iter().find(|l| &l.name == name) {
                        None => {
                            reasons.push(format!("junction {name}: missing from the text geometry"))
                        }
                        Some(layout) => match junction_cell_rows(geometry, layout) {
                            Ok(rows) => junction_rows.push(rows),
                            Err(error) => reasons.push(format!("junction {name}: {error:#}")),
                        },
                    }
                }
            }
        }
    }
    let width = slice_width(sections);
    if let Some(widest) = evaluated
        .iter()
        .flatten()
        .map(|t| t.boundaries.len() - 1)
        .max()
        && widest > width
    {
        reasons.push(format!(
            "flow distribution: {widest} slices exceed the measured width rule ({width})"
        ));
    }
    if !reasons.is_empty() {
        return Err(Refused { reasons }.into());
    }
    let evaluated: Vec<SectionTables> = evaluated.into_iter().map(Result::unwrap).collect();
    let auxiliary: Vec<Vec<[f32; VALUE_COLUMNS]>> =
        auxiliary.into_iter().map(Result::unwrap).collect();
    debug_assert_eq!(
        htab_sections(geometry).len(),
        sections.len() + auxiliary.len()
    );
    let cells: Vec<Vec<[f32; 3]>> = cells.into_iter().map(Result::unwrap).collect();
    let n = sections.len();
    let mut datasets = Vec::new();
    let mut put = |group: &str, name: &str, shape: Vec<usize>, values: Values| {
        debug_assert_eq!(shape.iter().product::<usize>(), values.len());
        datasets.push(Table {
            path: format!("{group}/{name}"),
            shape,
            values,
        });
    };

    // Property tables.
    let downstream = downstream_cell_values(geometry);
    let mut xsec_info = Vec::with_capacity((n + auxiliary.len()) * 3);
    let mut xsec_value = Vec::new();
    let all_rows = evaluated.iter().map(|t| &t.rows).chain(&auxiliary);
    for (rows, ds) in all_rows.zip(&downstream) {
        xsec_info.push(i32::try_from(xsec_value.len() / VALUE_COLUMNS)?);
        xsec_info.push(i32::try_from(rows.len())?);
        xsec_info.push(*ds);
        xsec_value.extend(rows.iter().flatten());
    }
    let (cell_info, cell_value) = packed(&cells);
    put(
        PROPERTY_TABLES,
        "Cell Info",
        vec![cells.len(), 2],
        Values::I32(cell_info),
    );
    put(
        PROPERTY_TABLES,
        "Cell Value",
        vec![cell_value.len() / 3, 3],
        Values::F32(cell_value),
    );
    if !geometry.junctions.is_empty() {
        let (info, value) = packed(&junction_rows);
        put(
            PROPERTY_TABLES,
            "Junction Cell Info",
            vec![junction_rows.len(), 2],
            Values::I32(info),
        );
        put(
            PROPERTY_TABLES,
            "Junction Cell Value",
            vec![value.len() / 3, 3],
            Values::F32(value),
        );
    }
    put(
        PROPERTY_TABLES,
        "XSEC Info",
        vec![n + auxiliary.len(), 3],
        Values::I32(xsec_info),
    );
    let rows = xsec_value.len() / VALUE_COLUMNS;
    put(
        PROPERTY_TABLES,
        "XSEC Value",
        vec![rows, VALUE_COLUMNS],
        Values::F32(xsec_value),
    );

    // Flow distribution. Native appends one all-zero row after the packed rows.
    let total: usize = evaluated.iter().map(|t| t.slices.len()).sum::<usize>() + 1;
    let mut info = Vec::with_capacity(n * 3);
    let mut stations = vec![0.0f32; n * (width + 1)];
    let mut water = Vec::with_capacity(total * 3);
    let mut slice_values: Vec<Vec<f32>> = vec![vec![0.0; total * width]; 6];
    let mut row = 0usize;
    for (index, t) in evaluated.iter().enumerate() {
        info.push(i32::try_from(row)?);
        info.push(i32::try_from(t.slices.len())?);
        info.push(i32::try_from(t.boundaries.len() - 1)?);
        stations[index * (width + 1)..][..t.boundaries.len()].copy_from_slice(&t.boundaries);
        for s in &t.slices {
            water.extend(s.water_surface);
            let outputs = [
                &s.area,
                &s.conveyance,
                &s.velocity_factor,
                &s.shear_factor,
                &s.top_width,
                &s.wetted_perimeter,
            ];
            for (target, output) in slice_values.iter_mut().zip(outputs) {
                target[row * width..][..output.len()].copy_from_slice(output);
            }
            row += 1;
        }
    }
    water.extend([0.0; 3]);
    for (name, values) in SLICE_DATASETS.iter().zip(slice_values) {
        put(
            FLOW_DISTRIBUTION,
            name,
            vec![total, width],
            Values::F32(values),
        );
    }
    put(FLOW_DISTRIBUTION, "Info", vec![n, 3], Values::I32(info));
    put(
        FLOW_DISTRIBUTION,
        "Stations",
        vec![n, width + 1],
        Values::F32(stations),
    );
    put(
        FLOW_DISTRIBUTION,
        "Water Surface",
        vec![total, 3],
        Values::F32(water),
    );

    // Section properties.
    put(
        XSEC_PROPERTIES,
        "ELV",
        vec![n],
        Values::F32(evaluated.iter().map(|t| t.elv).collect()),
    );
    put(
        XSEC_PROPERTIES,
        "Z_OB_Store",
        vec![n],
        Values::F32(evaluated.iter().map(|t| t.store).collect()),
    );
    for (name, values) in float_properties(sections) {
        put(XSEC_PROPERTIES, name, vec![n], Values::F32(values));
    }
    for name in ["Manning Flow Table", "Manning Seasonal Table"] {
        put(XSEC_PROPERTIES, name, vec![n], Values::I32(vec![0; n]));
    }
    datasets.sort_by(|a, b| a.path.cmp(&b.path));
    Ok(Tables {
        sections: n,
        slice_width: width,
        datasets,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EQUAL_ROUGHNESS_CHANNEL_BREAK, ElevationGrid, ObstructionBlock};

    /// A V-shaped valley 600 stations wide with the channel between 100 and 300.
    fn valley(banks: [f32; 2], manning: Vec<[f32; 2]>) -> Section {
        Section {
            id: "River, Reach (1)".into(),
            reach: ["River".into(), "Reach".into()],
            rs: "1".into(),
            points: vec![[0.0, 100.0], [200.0, 0.0], [400.0, 0.0], [600.0, 100.0]],
            manning,
            banks,
            flow_slices: [1, 1, 1],
            levees: [None, None],
            grid: ElevationGrid {
                start: 0.5,
                increment: 1.0,
                count: 20,
            },
            lengths: [100.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        }
    }

    fn geometry(section: Section) -> Geometry {
        Geometry {
            sections: vec![section],
            unsupported: Vec::new(),
            reaches: Vec::new(),
            junctions: Vec::new(),
            inline: Vec::new(),
        }
    }

    fn refusal_reasons(geometry: &Geometry) -> Vec<String> {
        match tables(geometry, None) {
            Ok(_) => Vec::new(),
            Err(error) => error.downcast_ref::<Refused>().unwrap().reasons.clone(),
        }
    }

    /// The Rio Toro Negro layout: banks inside the section, equal roughness on
    /// both sides of an interior channel breakpoint, no obstruction.
    fn repeated_roughness() -> Vec<[f32; 2]> {
        vec![[0.0, 0.075], [100.0, 0.065], [250.0, 0.065], [300.0, 0.074]]
    }

    #[test]
    fn equal_roughness_channel_break_with_overbanks_is_refused() {
        let section = valley([100.0, 300.0], repeated_roughness());
        // The diagnostic comparison still evaluates the section.
        assert!(crate::cross_section_rows(&section).is_ok());
        let reasons = refusal_reasons(&geometry(section));
        assert_eq!(reasons.len(), 1, "{reasons:?}");
        assert!(
            reasons[0].starts_with(&format!(
                "{EQUAL_ROUGHNESS_CHANNEL_BREAK}: River, Reach (1): "
            )),
            "{}",
            reasons[0]
        );
    }

    #[test]
    fn refusal_names_a_breakpoint_beside_one_overbank_only() {
        // Banks end on the right-hand ground end; the left overbank remains.
        let section = valley(
            [100.0, 600.0],
            vec![[0.0, 0.075], [100.0, 0.065], [250.0, 0.065]],
        );
        assert!(section.unqualified_hydraulics().is_some());
    }

    #[test]
    fn qualified_channel_layouts_are_admitted() {
        // A full-width channel (no overbank), as in the Simplified Physical
        // Breaching levee geometry.
        let full_width = valley(
            [0.0, 600.0],
            vec![[0.0, 0.04], [250.0, 0.04], [400.0, 0.04]],
        );
        assert!(full_width.unqualified_hydraulics().is_none());
        // A different roughness across the interior breakpoint, even if the
        // station row is duplicated in the authored Manning table.
        let distinct = valley(
            [100.0, 300.0],
            vec![[0.0, 0.075], [100.0, 0.065], [250.0, 0.055], [300.0, 0.074]],
        );
        assert!(distinct.unqualified_hydraulics().is_none());
        let duplicate_station = valley(
            [100.0, 300.0],
            vec![
                [0.0, 0.075],
                [100.0, 0.065],
                [250.0, 0.055],
                [250.0, 0.055],
                [300.0, 0.074],
            ],
        );
        assert!(duplicate_station.unqualified_hydraulics().is_none());
        // A breakpoint on a bank station is not interior to the channel.
        let on_bank = valley(
            [100.0, 300.0],
            vec![[0.0, 0.065], [100.0, 0.065], [300.0, 0.065]],
        );
        assert!(on_bank.unqualified_hydraulics().is_none());
        // Obstruction blocks (the navigation-dam pools) are retained evidence.
        let mut obstructed = valley([100.0, 300.0], repeated_roughness());
        obstructed.obstructions.push(ObstructionBlock {
            left: 120.0,
            right: 140.0,
            elevation: 5.0,
        });
        assert!(obstructed.unqualified_hydraulics().is_none());
        for section in [full_width, distinct, duplicate_station, on_bank, obstructed] {
            let reasons = refusal_reasons(&geometry(section));
            assert!(
                reasons
                    .iter()
                    .all(|r| !r.contains(EQUAL_ROUGHNESS_CHANNEL_BREAK)),
                "{reasons:?}"
            );
        }
    }

    #[test]
    fn refuses_multiple_inline_structures_in_one_reach_cell() {
        let geometry = Geometry {
            sections: Vec::new(),
            unsupported: vec![INLINE_SHARED_CELL],
            reaches: Vec::new(),
            junctions: Vec::new(),
            inline: Vec::new(),
        };
        let error = tables(&geometry, None).expect_err("a shared inline cell cannot be written");
        let refusal = error.downcast_ref::<Refused>().unwrap();
        assert_eq!(
            refusal.reasons,
            ["geometry: multiple inline structures in one reach cell"]
        );
    }
}
