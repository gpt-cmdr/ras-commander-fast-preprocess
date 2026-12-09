#![forbid(unsafe_code)]

//! Cross-section HTAB for the 7.0.2 elevation grid and hydraulic variables.
//! See the qualification record before using these tables in a solver.

/// A diagnostic or reading switch from the environment, read once per call
/// site (`std::env::var_os` is a system call; several switches sit on the
/// bridge solver's hot paths).
macro_rules! env_flag {
    ($name:literal) => {{
        static FLAG: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *FLAG.get_or_init(|| std::env::var_os($name).is_some())
    }};
}

pub mod bridge;
mod cells;
pub mod culvert;
mod flow;
mod geometry;
mod inline;
mod lid;
mod pilot;
mod plan_scope;
pub use plan_scope::{PlanGeometry, plan_geometry, plan_geometry_for_plan};
mod text;
pub use cells::{CellPair, cell_pair_rows, reach_cell_pairs, reach_cell_rows};
pub use flow::flow_distribution_stations;
pub use inline::{InlineSection, merged_inline_profile};
pub use lid::Lid;
pub use pilot::{PilotLag, PilotRows, add_pilot, pilot_rows};
pub use text::{x_round_trip, x_text};
mod hydraulic;
mod junctions;
mod slices;
pub use junctions::{JunctionLayout, downstream_cell_values, junction_cell_rows, junction_layouts};
pub use slices::{SliceEvaluator, SliceRow};
mod native_trig;
pub use native_trig::{native_acosf, native_asinf, native_cosf, native_sinf};
mod placeholder;
pub use placeholder::pure_2d_tables;
mod power;
pub use power::{PowerBody, native_powf, power_body, powf_l9, powf_legacy, set_power_body};
mod properties;
mod storage;
mod tables;
mod topology;
pub use properties::{float_properties, overbank_storage_elevation, storage_properties};
pub use tables::{
    FLOW_DISTRIBUTION, Refused, SLICE_DATASETS, Table, Tables, Values, slice_width, tables,
    tables_with_mesh,
};

pub use geometry::{Geometry, Reach, htab_sections, read_geometry};
pub use hydraulic::{ElevationGrid, VALUE_COLUMNS};
pub use storage::{STORAGE_AREAS, polygon_area, polygon_areas, polygon_inputs_sha256};
pub use topology::{
    Element, GEOM_PREPROCESS, GroupAttribute, Product, TOPOLOGY_GROUPS, Topology, TopologyInput,
    apply_ungaged_inflows, compare as compare_topology, compile as compile_topology,
    compile_unchecked as compile_topology_unchecked, compile_with_mesh_laterals,
    read_topology_input, refusal_reasons as topology_refusals,
};

use anyhow::{Context, Result};
use hydraulic::PreparedSection;

pub const PROPERTY_TABLES: &str = "Geometry/Cross Sections/Property Tables";
pub const XSEC_PROPERTIES: &str = "Geometry/GeomPreprocess/XSEC Properties";

#[derive(Clone, Copy, Debug)]
pub struct IneffectiveBlock {
    pub left: f32,
    pub right: f32,
    pub elevation: f32,
    pub permanent: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct ObstructionBlock {
    pub left: f32,
    pub right: f32,
    pub elevation: f32,
}

#[derive(Clone, Copy, Debug)]
pub struct Levee {
    pub station: f32,
    pub elevation: f32,
}

/// A pilot channel (`PC Invert`, `PC Width`, `PC Mann`).
#[derive(Clone, Copy, Debug)]
pub struct Pilot {
    /// The pilot invert after the `.x##` text round trip.
    pub invert: f32,
    pub width: f32,
    pub mann: f32,
}

#[derive(Clone, Debug)]
pub struct Section {
    pub id: String,
    pub reach: [String; 2],
    /// The river station text (`RS`).
    pub rs: String,
    pub points: Vec<[f32; 2]>,
    pub manning: Vec<[f32; 2]>,
    pub banks: [f32; 2],
    pub flow_slices: [i32; 3],
    pub levees: [Option<Levee>; 2],
    pub grid: ElevationGrid,
    pub lengths: [f32; 3],
    pub ineffective: Vec<IneffectiveBlock>,
    pub obstructions: Vec<ObstructionBlock>,
    pub unsupported: Vec<&'static str>,
    /// Describes authored Manning's n stations that are repeated or missing.
    /// The HTAB path normalizes them; the slice path refuses them.
    pub manning_irregular: Option<&'static str>,
    /// The pilot channel, if the section has one.
    pub pilot: Option<Pilot>,
    /// Whether this is an inline structure's auxiliary section, whose HTAB
    /// start the preprocessor sets itself.
    pub inline_auxiliary: bool,
    /// The lid of a closed-conduit section; `points` then hold the ground
    /// clipped to its low chord.
    pub lid: Option<Lid>,
    /// Bridge face records: the terminal walls stand only once the water is
    /// above both end points (Junction 9.55 face tables, rows 24 to 33).
    pub walls_above_both_ends: bool,
}

impl Section {
    /// Row 0 of the HTAB: the minimum bed elevation inside the levee limits
    /// Points left of a left levee or right of a right
    /// levee are excluded; a point on a levee station counts as inside.
    /// This is also `ZMN` − 0.01 and the reach-cell z₀.
    pub fn invert(&self) -> f32 {
        let [left, right] = self.levees;
        self.points
            .iter()
            .filter(|p| {
                left.is_none_or(|levee| p[0] >= levee.station)
                    && right.is_none_or(|levee| p[0] <= levee.station)
            })
            .map(|p| p[1])
            .fold(f32::INFINITY, f32::min)
    }

    /// The effective minimum: the lowest bed inside the levee limits and
    /// outside every ineffective-flow block. Points strictly inside a block
    /// are excluded and the ground at each block edge, interpolated on its
    /// authored pair, is included. `ZMN` is this + 0.01 and the HTAB grid
    /// start is raised to `ZMN` + 0.05 when the request is at or below `ZMN`.
    ///
    /// Round 6, section 5 confirms the rule natively for permanent and
    /// nonpermanent blocks alike. A block whose crest is not above the lowest
    /// bed inside it (points strictly inside and the edge grounds) excludes
    /// nothing
    /// A blank crest is infinite.
    pub fn effective_minimum(&self) -> f32 {
        let [left, right] = self.levees;
        let inside_levees = |x: f32| {
            left.is_none_or(|levee| x >= levee.station)
                && right.is_none_or(|levee| x <= levee.station)
        };
        let points = &self.points;
        let edge_ground = |edge: f32| {
            let i = points.partition_point(|p| p[0] < edge);
            if i == 0 || i == points.len() || points[i][0] == edge {
                return None;
            }
            let ([xa, za], [xb, zb]) = (points[i - 1], points[i]);
            Some(za + (edge - xa) * ((zb - za) / (xb - xa)))
        };
        let excluding: Vec<&IneffectiveBlock> = self
            .ineffective
            .iter()
            .filter(|block| {
                let bed = points
                    .iter()
                    .filter(|p| block.left < p[0] && p[0] < block.right)
                    .map(|p| p[1])
                    .chain(
                        [block.left, block.right]
                            .into_iter()
                            .filter_map(edge_ground),
                    )
                    .fold(f32::INFINITY, f32::min);
                block.elevation.is_nan() || block.elevation > bed
            })
            .collect();
        let mut minimum = points
            .iter()
            .filter(|p| inside_levees(p[0]))
            .filter(|p| {
                !excluding
                    .iter()
                    .any(|block| block.left < p[0] && p[0] < block.right)
            })
            .map(|p| p[1])
            .fold(f32::INFINITY, f32::min);
        for block in &excluding {
            for edge in [block.left, block.right] {
                if let Some(ground) = edge_ground(edge).filter(|_| inside_levees(edge)) {
                    minimum = minimum.min(ground);
                }
            }
        }
        minimum
    }

    /// The bed the grid start is checked against: the effective minimum, or
    /// row 0 for an inline auxiliary section, whose start (E₀ + 0.01) + 0.5
    /// is used as given.
    fn grid_bed(&self) -> f32 {
        if self.inline_auxiliary {
            self.invert()
        } else {
            self.effective_minimum()
        }
    }

    /// The HTAB elevation column: row 0, then the grid.
    pub fn elevations(&self) -> Result<Vec<f32>> {
        self.grid.elevations(self.invert(), self.grid_bed())
    }

    /// `ZSTRT`, the first grid elevation.
    pub fn grid_start(&self) -> f32 {
        self.grid.effective_start(self.grid_bed())
    }

    /// The minimum elevation of the whole station-elevation profile.
    pub fn profile_minimum(&self) -> f32 {
        self.points
            .iter()
            .map(|p| p[1])
            .fold(f32::INFINITY, f32::min)
    }

    /// Whether the left and right bank stations lie strictly inside the
    /// station range of the ground profile, so that at least one overbank
    /// exists.
    fn has_overbank(&self) -> bool {
        let [left, right] = self.banks;
        match (self.points.first(), self.points.last()) {
            (Some(first), Some(last)) => left > first[0] || right < last[0],
            _ => false,
        }
    }

    /// Whether an interior Manning's n breakpoint repeats the roughness of the
    /// interval before it inside the channel (strictly between the banks).
    /// Same-station rows are collapsed to their final effective roughness first
    /// so duplicate rows at one station are not mistaken for two intervals.
    fn has_equal_roughness_channel_break(&self) -> bool {
        let [left, right] = self.banks;
        let mut effective: Vec<[f32; 2]> = Vec::with_capacity(self.manning.len());
        for &row in &self.manning {
            if let Some(last) = effective.last_mut() {
                if last[0] == row[0] {
                    last[1] = row[1];
                    continue;
                }
            }
            effective.push(row);
        }
        effective
            .windows(2)
            .any(|pair| left < pair[1][0] && pair[1][0] < right && pair[0][1] == pair[1][1])
    }

    /// The reason the production path refuses this section, as a typed code
    /// and a detail, or `None` when the section is admitted.
    ///
    /// The retained comparisons admit a channel subdivided by an equal-roughness
    /// breakpoint in two layouts only: a full-width channel (no overbank, the
    /// Simplified Physical Breaching levee geometry) and a section with
    /// obstruction blocks (Mississippi navigation-dam pools). Native 7.0.2
    /// reports an undivided channel conveyance for the same breakpoint on a
    /// section with overbanks and no obstruction (Rio Toro Negro: 23 sections,
    /// channel conveyance differing by up to 5 %), which this kernel does not
    /// reproduce. Diagnostic comparison ([`cross_section_rows`]) still
    /// evaluates such a section.
    pub fn unqualified_hydraulics(&self) -> Option<(&'static str, &'static str)> {
        (self.obstructions.is_empty()
            && self.has_overbank()
            && self.has_equal_roughness_channel_break())
        .then_some((
            EQUAL_ROUGHNESS_CHANNEL_BREAK,
            "an interior Manning's n breakpoint repeats the neighbouring roughness inside \
             a channel with overbanks; the native channel conveyance for this layout is \
             not reproduced",
        ))
    }
}

/// Typed refusal code of a cross section whose channel is subdivided by a
/// Manning's n breakpoint that repeats the neighbouring roughness, on a
/// section with overbanks and no obstruction blocks.
pub const EQUAL_ROUGHNESS_CHANNEL_BREAK: &str = "xs-equal-roughness-channel-break";

pub fn cross_section_rows(section: &Section) -> Result<Vec<[f32; VALUE_COLUMNS]>> {
    make_rows(section)
}

/// Evaluate one HTAB row at an arbitrary water-surface elevation.
pub fn evaluate_section(section: &Section, water: f32) -> Result<[f32; VALUE_COLUMNS]> {
    anyhow::ensure!(
        section.unsupported.is_empty(),
        "{}: {}",
        section.id,
        section.unsupported.join(", ")
    );
    let mut row = PreparedSection::new(section)?.at(water);
    row[0] = water;
    Ok(row)
}

/// The water surfaces of a section's flow-distribution rows: the HTAB
/// evaluation elevations. For an ordinary section these are the grid (the
/// elevation column without row 0); for a pilot section, the pilot top and
/// then the grid, the elevations its HTAB rows 1, 2, … are evaluated.
pub fn flow_waters(section: &Section) -> Result<Vec<f32>> {
    if section.lid.is_some() {
        return Ok(lid::lid_table(section)?.waters);
    }
    if section.pilot.is_some() {
        return pilot::pilot_waters(section, PilotLag::Native);
    }
    Ok(section.elevations()?[1..].to_vec())
}

/// Evaluate the understood portion of the section for an oracle comparison.
/// Rows from sections with unsupported inputs are excluded by the caller.
/// This is the HTAB elevation column, row 0 included; a pilot section has
/// one more row than its grid.
pub fn cross_section_grid(section: &Section) -> Result<Vec<f32>> {
    if section.lid.is_some() {
        return Ok(lid::lid_table(section)?.rows.iter().map(|r| r[0]).collect());
    }
    if section.pilot.is_some() {
        return pilot::pilot_elevations(section);
    }
    section.elevations()
}

/// [`flow_waters`] behind a placeholder for row 0, so that index k + 1 is
/// the water of flow-distribution row k.
pub fn flow_grid(section: &Section) -> Result<Vec<f32>> {
    Ok(std::iter::once(f32::NAN)
        .chain(flow_waters(section)?)
        .collect())
}

fn make_rows(section: &Section) -> Result<Vec<[f32; VALUE_COLUMNS]>> {
    if section.lid.is_some() && section.unsupported.is_empty() {
        return Ok(lid::lid_table(section)?.rows);
    }
    if section.pilot.is_some() {
        return Ok(pilot::pilot_rows(section, PilotLag::Native)?.rows);
    }
    anyhow::ensure!(
        section.unsupported.is_empty(),
        "{}: {}",
        section.id,
        section.unsupported.join(", ")
    );
    let prepared =
        PreparedSection::new(section).with_context(|| format!("cross section {}", section.id))?;
    let elevations = cross_section_grid(section)?;
    let mut rows = Vec::with_capacity(elevations.len());
    for (index, z) in elevations.into_iter().enumerate() {
        let mut row = if index == 0 {
            [0.0; VALUE_COLUMNS]
        } else {
            prepared.at(z)
        };
        row[0] = z;
        if index <= 1 {
            row[20] = 1.0;
            row[22] = 1.0;
        }
        rows.push(row);
    }
    if let Some(reason) = prepared.unresolved() {
        anyhow::bail!("{}: {reason} requires native preprocessing", section.id);
    }
    Ok(rows)
}
