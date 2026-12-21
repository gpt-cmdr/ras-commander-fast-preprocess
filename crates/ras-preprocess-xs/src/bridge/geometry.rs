use std::borrow::Cow;

use anyhow::{Context, Result, ensure};
use hdf5_reader::Hdf5File;
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use super::{
    EnergyBridge, Friction, ReachLoss,
    table::{FaceAbove, FloatingDebris, TableSpec},
};
use crate::{
    Section,
    geometry::{Record, floats, integer, read_geometry, records, slice, text},
};

const STRUCTURES: &str = "Geometry/Structures";

/// Low-flow methods and coefficients authored for one bridge opening.
#[derive(Clone, Copy, Debug, Default)]
pub struct Methods {
    /// Selector word
    /// 0 highest energy, 1 method (falls
    /// back to energy when not enabled), 2 Yarnell, 3 WSPRO, 6 momentum.
    pub selected: i32,
    pub energy: bool,
    pub momentum_cd: Option<f32>,
    pub yarnell_k: Option<f32>,
    pub wspro: bool,
    /// High flow by energy (true) or pressure and weir (false).
    pub high_energy: bool,
    pub momentum_friction: bool,
    pub momentum_weight: bool,
}

/// Authored inputs for the experimental bridge solver.
pub struct BridgeGeometry {
    pub id: String,
    pub methods: Methods,
    pub(super) wspro: Option<super::wspro::Parameters>,
    sections: [Section; 4],
    /// Downstream and upstream faces without piers.
    open_faces: [Section; 2],
    ceilings: [f32; 4],
    losses: [ReachLoss; 3],
    pier_ground: [Vec<Vec<[f32; 2]>>; 2],
    /// `HTAB HW Max`.
    pub hw_max: f32,
    /// Low and high chord of the downstream and upstream faces.
    pub chords: [(f32, f32); 2],
    /// Ground at the bank stations of the four records.
    pub bank_ground: [[f32; 2]; 4],
    /// Highest ground of the four records (faces: the adjacent approach).
    pub top_ground: [f32; 4],
    /// Property-table readings.
    pub tables: TableOptions,
    /// Pressure and roadway-weir inputs.
    pub high_flow: HighFlow,
    /// The upstream roadway crest with authored panel boundaries for automatic ranges.
    pub(super) authored_upstream_roadway: Option<super::pressure::Roadway>,
    /// Downstream and upstream face profiles above the low chord.
    pub faces_above: [FaceAbove; 2],
    /// Downstream and upstream face profiles above the low chord without piers.
    pub open_faces_above: [FaceAbove; 2],
    /// Lowest lid-profile elevation of each face (compiled lid with any pier caps).
    pub lid_min: [f32; 2],
    /// Highest ground elevation of each compiled face section.
    pub face_ground_max: [f32; 2],
    /// Pier-top suppression intervals `[a, b]` on each face where `|lid - ground| <= 0.01`.
    pub pier_top_intervals: [Vec<(f32, f32)>; 2],
    /// Lowest authored deck elevation of each face.
    pub deck_low: [f32; 2],
    /// Authored pressure and weir transition elevation, or the upstream low chord.
    pub low_chord_check: f32,
}

/// Pressure and weir inputs of one bridge.
#[derive(Clone, Debug)]
pub struct HighFlow {
    /// Full-pressure orifice coefficient.
    pub cd_pressure: f32,
    /// Sluice-gate coefficient.
    pub cd_sluice: f32,
    /// Maximum roadway submergence.
    pub max_submergence: f32,
    /// Roadways of the upstream and downstream faces.
    pub roadways: [super::pressure::Roadway; 2],
    /// `HTAB Max Flow` (NaN when unset).
    pub max_flow: f32,
    /// `Use EG for Pressure Criteria` as 0 or 1.
    pub eg_criteria: f32,
}

/// Switches for the face-table rows that leaves open.
#[derive(Clone, Copy, Debug)]
pub struct TableOptions {
    /// Use per-bridge property tables inside the bridge standard step.
    pub enabled: bool,
    /// Insert the bank ground elevations on the face tables.
    pub face_banks: bool,
    /// Insert top of ground + 1 and + 5 on the face tables.
    pub face_top_ground: bool,
}

impl Default for TableOptions {
    fn default() -> Self {
        Self {
            enabled: true,
            face_banks: true,
            face_top_ground: true,
        }
    }
}

impl BridgeGeometry {
    /// Use another friction-slope averaging for every step.
    pub fn set_friction(&mut self, friction: Friction) {
        for loss in &mut self.losses {
            loss.friction = friction;
        }
    }

    pub fn energy_solver(&self, cache: bool) -> Result<EnergyBridge<'_>> {
        let mut bridge =
            EnergyBridge::new(self.sections.each_ref(), self.ceilings, self.losses, cache)?;
        bridge.reuse_upstream_face_critical = self.is_roofed_standard_step();
        bridge.pier_ground = [
            Vec::new(),
            self.pier_ground[0].clone(),
            self.pier_ground[1].clone(),
            Vec::new(),
        ];
        // Face the native routine (the critical guard): the face record's highest ground
        // is that of the whole adjacent approach, and its grid is fixed.
        for face in [1, 2] {
            bridge.critical[face].top = self.top_ground[face];
            bridge.critical[face].fixed = true;
            // The real face record: its breaks, the high retry and the
            // validity test against field B.
            bridge.critical_real[face].top = self.top_ground[face];
            bridge.critical_real[face].invalid_near = Some(self.chords[face - 1].0);
            bridge.critical_real[face].lowest_energy = true;
            // Lid Froude hydraulic-depth reference: z - A / T evaluated at the
            // face's maximum compiled ground-with-piers elevation (floored at invert + 0.01).
            // Lid Froude and non-open-channel regime activate at lid_min + 0.01.
            let invert = super::table::profile_invert(&self.sections[face]);
            if self.pier_top_intervals[face - 1].is_empty() {
                let face_ground_max = self.sections[face]
                    .points
                    .iter()
                    .map(|p| p[1])
                    .fold(f32::NEG_INFINITY, f32::max);
                let z = face_ground_max.max(invert + 0.01);
                let (a, t) = bridge.exact_area_width(face, z);
                if a > 0.0 && t > 0.0 {
                    bridge.lid[face] = Some((self.lid_min[face - 1] + 0.01, z - a / t, invert));
                }
            } else {
                // Compound/stepped-pier faces: reference stage z_ref = max(face_ground_max, invert + 0.01)
                // with pier-top suppression intervals excluded so dry pier tops do not inflate A/T.
                let z_ref = self.face_ground_max[face - 1].max(invert + 0.01);
                let (a, t) = bridge.exact_area_width_suppressed(
                    face,
                    z_ref,
                    &self.pier_top_intervals[face - 1],
                );
                if a > 0.0 && t > 0.0 {
                    bridge.lid[face] = Some((self.lid_min[face - 1] + 0.01, z_ref - a / t, invert));
                }
            }
        }
        bridge.use_face_exact([&self.faces_above[0], &self.faces_above[1]])?;
        if self.tables.enabled {
            bridge.use_tables(&self.table_specs())?;
            let roofed = self.faces_above.iter().any(FaceAbove::has_compound_roof)
                || self
                    .open_faces_above
                    .iter()
                    .any(|face| face.openings.len() > 1);
            bridge.use_pier_tables(
                [&self.open_faces[0], &self.open_faces[1]],
                roofed.then_some([&self.faces_above[0], &self.faces_above[1]]),
                roofed.then_some([&self.open_faces_above[0], &self.open_faces_above[1]]),
                [self.chords[0].0, self.chords[1].0],
            )?;
            bridge.carry = true;
        }
        Ok(bridge)
    }

    /// Whether either face has a pier cap that lowers the soffit.
    pub fn has_pier_caps(&self) -> bool {
        self.faces_above.iter().any(FaceAbove::has_pier_caps)
    }

    pub(super) fn is_roofed_standard_step(&self) -> bool {
        let methods = self.methods;
        methods.high_energy
            && methods.energy
            && methods.yarnell_k.is_none()
            && methods.momentum_cd.is_none()
            && !methods.wspro
            && self.faces_above.iter().all(FaceAbove::is_roofed)
    }

    pub(super) fn is_sloped_deck_standard_step(&self) -> bool {
        let methods = self.methods;
        methods.high_energy
            && methods.energy
            && methods.yarnell_k.is_none()
            && methods.momentum_cd.is_none()
            && !methods.wspro
            && self
                .faces_above
                .iter()
                .all(FaceAbove::is_single_sloped_opening)
    }

    pub fn sections(&self) -> &[Section; 4] {
        &self.sections
    }

    /// The three reach-loss records (lengths, coefficients, friction mode).
    pub fn losses(&self) -> &[ReachLoss; 3] {
        &self.losses
    }

    pub fn open_faces(&self) -> &[Section; 2] {
        &self.open_faces
    }

    /// Section-array field D: word field E of the upstream face record, the
    /// minimum of that face's own over-deck profile (segment 3) + 0.01
    /// Per face: the
    /// downstream face does not enter.
    pub fn upstream_deck_floor(&self) -> f32 {
        let deck = self.faces_above[1]
            .crest
            .iter()
            .flat_map(|s| [s.crest_left, s.crest_right])
            .fold(f32::INFINITY, f32::min);
        let deck = if deck.is_finite() {
            deck
        } else {
            self.chords[1].1
        };
        deck + 0.01
    }

    pub fn ceilings(&self) -> [f32; 4] {
        self.ceilings
    }

    /// Row-elevation inputs of the four property tables.
    pub fn table_specs(&self) -> [TableSpec; 4] {
        std::array::from_fn(|slot| {
            let face = (slot == 1 || slot == 2)
                .then(|| (self.chords[slot - 1].0, self.deck_low[slot - 1]));
            let is_face = face.is_some();
            TableSpec {
                top: self.hw_max,
                chords: face.map(|(low, high)| (low, high + 0.01)),
                banks: if !is_face || self.tables.face_banks {
                    self.bank_ground[slot].to_vec()
                } else {
                    Vec::new()
                },
                top_ground: (!is_face || self.tables.face_top_ground)
                    .then_some(self.top_ground[slot]),
                face: is_face.then(|| self.faces_above[slot - 1].clone()),
            }
        })
    }
}

/// HTAB request of one structure (Structures/Attributes).
#[derive(Clone, Debug)]
pub struct HtabRequest {
    pub name: String,
    pub kind: String,
    /// `HTAB FF Points` (N).
    pub free_flow_points: u32,
    /// `HTAB RC Count` (submerged curves).
    pub curves: u32,
    /// `HTAB RC Points`.
    pub curve_points: u32,
    pub hw_max: f32,
    pub tw_max: f32,
    /// `HTAB Max Flow`; NaN when unset.
    pub max_flow: f32,
}

/// The HTAB requests of every structure, in record order.
pub fn htab_requests(hdf: &GeometryHdf) -> Result<Vec<HtabRequest>> {
    let file = hdf.file();
    let structures = records(&file.dataset(&format!("{STRUCTURES}/Attributes"))?)?;
    structures
        .iter()
        .map(|row| {
            Ok(HtabRequest {
                name: text(row, "Groupname")?.to_owned(),
                kind: text(row, "Type")?.to_owned(),
                free_flow_points: u32::try_from(integer(row, "HTAB FF Points")?.max(0))?,
                curves: u32::try_from(integer(row, "HTAB RC Count")?.max(0))?,
                curve_points: u32::try_from(integer(row, "HTAB RC Points")?.max(0))?,
                hw_max: floats(row, "HTAB HW Max")?,
                tw_max: floats(row, "HTAB TW Max")?,
                max_flow: floats(row, "HTAB Max Flow")?,
            })
        })
        .collect()
}

/// Check the authored bridge inputs of the qualified single-opening class.
pub fn validate_flat_bridge(hdf: &GeometryHdf) -> Result<()> {
    let file = hdf.file();
    let attrs = records(&file.dataset(&format!("{STRUCTURES}/Attributes"))?)?;
    let info = records(&file.dataset(&format!("{STRUCTURES}/Table Info"))?)?;
    let coefs = records(&file.dataset(&format!("{STRUCTURES}/Bridge Coefficient Attributes"))?)?;
    let ([row], [info], [coef]) = (attrs.as_slice(), info.as_slice(), coefs.as_slice()) else {
        anyhow::bail!("expected one bridge and one set of bridge coefficients");
    };
    validate_flat_bridge_records(hdf, row, info, coef)
}

/// Check one named bridge structure against the qualified single-opening flat-bridge
/// admission rules, even when the parent geometry also contains other structures.
pub fn validate_flat_bridge_structure(hdf: &GeometryHdf, name: &str) -> Result<()> {
    validate_named_bridge(hdf, name, validate_flat_bridge_records)
}

/// Validate the single-opening sloped deck used with low- and high-flow standard step.
pub fn validate_energy_deck_bridge_structure(hdf: &GeometryHdf, name: &str) -> Result<()> {
    validate_named_bridge(hdf, name, validate_energy_deck_bridge_records)
}

fn validate_named_bridge(
    hdf: &GeometryHdf,
    name: &str,
    validate: impl Fn(&GeometryHdf, &Record, &Record, &Record) -> Result<()>,
) -> Result<()> {
    let file = hdf.file();
    let attrs = records(&file.dataset(&format!("{STRUCTURES}/Attributes"))?)?;
    let infos = records(&file.dataset(&format!("{STRUCTURES}/Table Info"))?)?;
    let coefs = records(&file.dataset(&format!("{STRUCTURES}/Bridge Coefficient Attributes"))?)?;
    ensure!(
        attrs.len() == infos.len(),
        "structure attributes and table info row counts differ"
    );
    for (struct_idx, (row, info)) in attrs.iter().zip(&infos).enumerate() {
        if text(row, "Type")? != "Bridge" {
            continue;
        }
        let id = format!(
            "{}, {} ({})",
            text(row, "River")?.trim(),
            text(row, "Reach")?.trim(),
            text(row, "RS")?.trim(),
        );
        let coef = coefs
            .iter()
            .find(|c| integer(c, "Structure ID").is_ok_and(|sid| sid as usize == struct_idx))
            .with_context(|| format!("missing bridge coefficients for {id}"))?;
        if id == name {
            return validate(hdf, row, info, coef);
        }
    }
    anyhow::bail!("bridge {name} not found")
}

fn validate_energy_deck_bridge_records(
    hdf: &GeometryHdf,
    row: &Record,
    info: &Record,
    coef: &Record,
) -> Result<()> {
    ensure!(
        text(row, "US Type")? == "XS" && text(row, "DS Type")? == "XS",
        "the bridge must connect two cross sections"
    );
    for flag in [
        "Culvert Groups",
        "Gate Groups",
        "Ice Option",
        "Use WS for Weir Reference",
        "Use Override HW Connectivity",
        "Use Override TW Connectivity",
        "Use Override HTabIBCurves",
        "Use RC Family",
    ] {
        ensure!(
            integer(row, flag)? == 0,
            "unsupported bridge setting {flag}"
        );
    }
    for field in [
        "Weir Skew",
        "Pier Skew",
        "BR Struct Mann",
        "BR Contraction",
        "BR Expansion",
    ] {
        ensure!(
            floats(row, field)? == 0.0,
            "unsupported bridge setting {field}"
        );
    }
    ensure!(
        integer(row, "Use Critical US")? == 1
            && integer(row, "Use EG for Pressure Criteria")? == 1
            && integer(coef, "Method")? == 0
            && integer(coef, "Low Standard Step")? == 1
            && integer(coef, "Use High Standard Step")? == 1
            && integer(coef, "Use Momentum")? == 0
            && integer(coef, "Use Yarnell")? == 0
            && integer(coef, "Use WSPro")? == 0,
        "expected standard-step energy with critical-depth checking"
    );
    ensure!(
        floats(row, "HTAB HW Max")?.is_finite()
            && floats(row, "HTAB TW Max")?.is_nan()
            && floats(row, "HTAB Max Flow")?.is_finite()
            && floats(row, "HTAB Max Flow")? > 0.0
            && floats(coef, "Low Cord Weir Check")?.is_nan()
            && integer(row, "HTAB FF Points")? == 50
            && integer(row, "HTAB RC Count")? == 50
            && integer(row, "HTAB RC Points")? == 20,
        "expected the standard 50/50/20 bridge request with automatic tailwater"
    );
    let profiles = pairs(hdf.file(), "Profile Data")?;
    for (lid, road) in [
        ("DS BR Lid Profile", "DS BR Weir Profile"),
        ("US BR Lid Profile", "US BR Weir Profile"),
    ] {
        ensure!(
            sloped_deck(
                profile(&profiles, info, lid)?,
                profile(&profiles, info, road)?,
            ),
            "expected a single sloped deck opening with vertical ends"
        );
    }
    Ok(())
}

fn sloped_deck(lid: &[[f32; 2]], road: &[[f32; 2]]) -> bool {
    let [start, left, roof_left, roof_right, right, end] = lid else {
        return false;
    };
    lid.iter().chain(road).flatten().all(|v| v.is_finite())
        && road.len() == 5
        && road[0][0] == start[0]
        && road[4][0] == end[0]
        && road.windows(2).all(|pair| pair[0][0] < pair[1][0])
        && start[0] < left[0]
        && left[0] == roof_left[0]
        && roof_left[0] < roof_right[0]
        && roof_right[0] == right[0]
        && right[0] < end[0]
        && left[1] < roof_left[1]
        && right[1] < roof_right[1]
        && has_sloped_soffit(lid)
}

fn validate_flat_bridge_records(
    hdf: &GeometryHdf,
    row: &Record,
    info: &Record,
    coef: &Record,
) -> Result<()> {
    ensure!(text(row, "Type")? == "Bridge", "expected a 1D bridge");
    let mut unsupported: Vec<&str> = Vec::new();
    for (record, flags) in [
        (
            row,
            &[
                "Culvert Groups",
                "Gate Groups",
                "Ice Option",
                "Use EG for Pressure Criteria",
                "Use WS for Weir Reference",
                "Use Override HW Connectivity",
                "Use Override TW Connectivity",
                "Use Override HTabIBCurves",
                "Use RC Family",
            ][..],
        ),
        (
            coef,
            &[
                "Use High Standard Step",
                "Use Momentum",
                "Use Yarnell",
                "Use WSPro",
            ][..],
        ),
    ] {
        for flag in flags {
            if integer(record, flag)? != 0 {
                unsupported.push(flag);
            }
        }
    }
    let profiles = pairs(hdf.file(), "Profile Data")?;
    let ds = profile(&profiles, info, "DS BR Lid Profile")?;
    let us = profile(&profiles, info, "US BR Lid Profile")?;
    if has_sloped_soffit(ds) || has_sloped_soffit(us) {
        unsupported.push("sloped soffit");
    }
    ensure!(
        unsupported.is_empty(),
        "unsupported bridge setting(s): {}",
        unsupported.join(", ")
    );
    ensure!(
        integer(row, "Use Critical US")? == 1
            && integer(coef, "Method")? == 1
            && integer(coef, "Low Standard Step")? == 1,
        "expected standard step with critical-depth checking and pressure-weir flow"
    );
    for flag in [
        "Weir Skew",
        "Pier Skew",
        "BR Struct Mann",
        "BR Contraction",
        "BR Expansion",
    ] {
        ensure!(
            floats(row, flag)? == 0.0,
            "unsupported bridge setting {flag}"
        );
    }
    let submergence = floats(row, "Weir Max Submergence")?;
    ensure!(
        (0.9..=0.95).contains(&submergence)
            && floats(row, "Weir Min Elevation")?.is_nan()
            && floats(row, "Weir Coef")? > 0.0
            && text(row, "Weir Shape")? == "Broad Crested",
        "expected a broad-crested roadway with a 90–95% submergence limit"
    );
    for field in ["Submerged Inlet Cd", "Submerged Inlet-Outlet Cd"] {
        let coefficient = floats(coef, field)?;
        ensure!(
            coefficient.is_finite() && (0.001..=3.0e38).contains(&coefficient),
            "invalid {field}"
        );
    }
    let hw = floats(row, "HTAB HW Max")?;
    let tw = floats(row, "HTAB TW Max")?;
    let q = floats(row, "HTAB Max Flow")?;
    ensure!(
        hw.is_finite()
            && tw.is_finite()
            && hw >= tw
            && q.is_finite()
            && q > 0.0
            && integer(row, "HTAB FF Points")? == 50
            && integer(row, "HTAB RC Count")? == 50
            && integer(row, "HTAB RC Points")? == 20,
        "expected finite HTAB limits and the standard 50/50/20 table sizes"
    );
    let ds_road = profile(&profiles, info, "DS BR Weir Profile")?;
    let us_road = profile(&profiles, info, "US BR Weir Profile")?;
    validate_flat_deck_profiles(ds, us, ds_road, us_road, tw)?;
    let low_chord_check = floats(coef, "Low Cord Weir Check")?;
    ensure!(
        !low_chord_check.is_finite() || low_chord_check == us[2][1],
        "custom Low Cord Weir Check overrides are outside the qualified flat-bridge scope"
    );
    let sections = read_geometry(hdf)?.sections;
    let [ds_index, us_index] = approach_indices(row, &sections)?;
    ensure!(
        sections[ds_index].levees.iter().all(Option::is_none)
            && sections[us_index].levees.iter().all(Option::is_none),
        "bridge approach levees are outside the qualified flat-bridge scope"
    );
    validate_flat_deck_ground(ds, &sections[ds_index].points, &sections[us_index].points)
}

fn approach_indices(row: &Record, sections: &[Section]) -> Result<[usize; 2]> {
    let mut indices = [0; 2];
    for (slot, face) in ["DS", "US"].into_iter().enumerate() {
        let id = format!(
            "{}, {} ({})",
            text(row, &format!("{face} River"))?,
            text(row, &format!("{face} Reach"))?,
            text(row, &format!("{face} RS"))?,
        );
        indices[slot] = sections
            .iter()
            .position(|section| section.id == id)
            .with_context(|| format!("missing approach {id}"))?;
    }
    Ok(indices)
}

fn validate_flat_deck_ground(
    lid: &[[f32; 2]],
    downstream: &[[f32; 2]],
    upstream: &[[f32; 2]],
) -> Result<()> {
    for (face, ground) in [("downstream", downstream), ("upstream", upstream)] {
        ground_clipped_opening(ground, lid[2], lid[3])
            .with_context(|| format!("{face} approach ground under the flat bridge lid"))?;
    }
    Ok(())
}

fn has_sloped_soffit(profile: &[[f32; 2]]) -> bool {
    let interior = match profile {
        [_, _, mid @ .., _, _] if mid.len() >= 2 => mid,
        _ => return false,
    };
    interior.windows(2).any(|w| w[0][1] != w[1][1])
}

fn validate_flat_deck_profiles(
    ds: &[[f32; 2]],
    us: &[[f32; 2]],
    ds_road: &[[f32; 2]],
    us_road: &[[f32; 2]],
    tw: f32,
) -> Result<()> {
    ensure!(
        !has_sloped_soffit(ds) && !has_sloped_soffit(us),
        "sloped soffits are outside the qualified flat-bridge scope"
    );
    ensure!(
        symmetric_flat_deck(ds, us, ds_road, us_road) && ds_road[0][1] < tw,
        "expected matching rectangular openings and a level roadway on both faces"
    );
    Ok(())
}

fn symmetric_flat_deck(
    ds: &[[f32; 2]],
    us: &[[f32; 2]],
    ds_road: &[[f32; 2]],
    us_road: &[[f32; 2]],
) -> bool {
    let ([start, left, roof_left, roof_right, right, end], [r0, r1]) = (ds, ds_road) else {
        return false;
    };
    ds == us
        && ds_road == us_road
        && ds.iter().chain(ds_road).flatten().all(|v| v.is_finite())
        && start[0] < left[0]
        && left[0] == roof_left[0]
        && roof_left[0] < roof_right[0]
        && roof_right[0] == right[0]
        && right[0] < end[0]
        && start[1] == left[1]
        && left[1] == right[1]
        && right[1] == end[1]
        && left[1] < roof_left[1]
        && roof_left[1] == roof_right[1]
        && r0[0] == start[0]
        && r1[0] == end[0]
        && roof_left[1] < r0[1]
        && r0[1] == r1[1]
}

pub fn read_bridges(
    hdf: &GeometryHdf,
    friction: Friction,
) -> Result<Vec<(String, Result<BridgeGeometry>)>> {
    ensure!(
        hdf.root_attributes()?.is_us_customary() == Some(true),
        "bridge energy candidate requires US customary units"
    );
    let file = hdf.file();
    let structures = records(&file.dataset(&format!("{STRUCTURES}/Attributes"))?)?;
    let table_info = records(&file.dataset(&format!("{STRUCTURES}/Table Info"))?)?;
    ensure!(
        structures.len() == table_info.len(),
        "bridge table info length mismatch"
    );
    let profiles = pairs(file, "Profile Data")?;
    let manning = if file.dataset(&format!("{STRUCTURES}/Mannings Data")).is_ok() {
        pairs(file, "Mannings Data")?
    } else {
        Vec::new()
    };
    let coefficient_rows =
        match file.dataset(&format!("{STRUCTURES}/Bridge Coefficient Attributes")) {
            Ok(dataset) => records(&dataset)?,
            Err(_) => Vec::new(),
        };
    let (piers, pier_data) =
        if let Ok(dataset) = file.dataset(&format!("{STRUCTURES}/Pier Attributes")) {
            (records(&dataset)?, pairs(file, "Pier Data")?)
        } else {
            (Vec::new(), Vec::new())
        };
    let (abutments, abutment_data) =
        if let Ok(dataset) = file.dataset(&format!("{STRUCTURES}/Abutment Attributes")) {
            (records(&dataset)?, pairs(file, "Abutment Data")?)
        } else {
            (Vec::new(), Vec::new())
        };
    let geometry = read_geometry(hdf)?;
    let section_attributes = records(&file.dataset("Geometry/Cross Sections/Attributes")?)?;
    ensure!(
        section_attributes.len() == geometry.sections.len(),
        "cross-section attribute length mismatch"
    );

    structures
        .iter()
        .zip(&table_info)
        .enumerate()
        .map(|(index, (row, info))| {
            let id = text(row, "Groupname")?.to_owned();
            let result = (|| {
                ensure!(
                    text(row, "Type")? == "Bridge" && integer(row, "Culvert Groups")? == 0,
                    "structure type {} is outside the single-bridge scope",
                    text(row, "Type")?
                );
                // Deck/weir skew and pier skew are applied in-place by the
                // geometry editor before writing HDF profiles and pier data;
                // preprocessing consumes the stored projected coordinates.
                // Single-opening bridges select the first Bridge Coefficient Attributes
                // record matching Structure ID (clamping opening index to record count).
                let c = coefficient_rows
                    .iter()
                    .find(|c| integer(c, "Structure ID").is_ok_and(|id| id as usize == index))
                    .context("missing bridge coefficient record")?;
                let enabled = |flag: &str| integer(c, flag).map(|v| v != 0);
                let methods = Methods {
                    selected: integer(c, "Method")?,
                    energy: enabled("Low Standard Step")?,
                    momentum_cd: enabled("Use Momentum")?
                        .then(|| floats(c, "Momentum Cd"))
                        .transpose()?,
                    yarnell_k: enabled("Use Yarnell")?
                        .then(|| floats(c, "Yarnell K"))
                        .transpose()?,
                    wspro: enabled("Use WSPro")?,
                    high_energy: enabled("Use High Standard Step")?,
                    momentum_friction: integer(row, "Use Friction in Momentum")? != 0,
                    momentum_weight: integer(row, "Use Weight in Momentum")? != 0,
                };
                let wspro = methods
                    .wspro
                    .then(|| super::wspro::Parameters::read(c, floats(row, "Weir Skew")?))
                    .transpose()?;
                if methods.momentum_cd.is_some()
                    && let Ok(mom_gen) = integer(c, "Momentum General")
                {
                    ensure!(
                        mom_gen == 0,
                        "general momentum method (Momentum General = {mom_gen}) is not implemented"
                    );
                }
                let [ds, us] = approach_indices(row, &geometry.sections)?;
                let [downstream, upstream] =
                    [geometry.sections[ds].clone(), geometry.sections[us].clone()];
                let ds_input =
                    bridge_face_input(&downstream, row, info, &profiles, &manning, "DS")?;
                let us_input = bridge_face_input(&upstream, row, info, &profiles, &manning, "US")?;
                let local_piers = piers.iter().filter(|pier| {
                    integer(pier, "Structure ID").is_ok_and(|id| id as usize == index)
                });
                let pier_free = local_piers.clone().next().is_none();
                let local_abutments = abutments.iter().filter(|abut| {
                    integer(abut, "Structure ID").is_ok_and(|id| id as usize == index)
                });
                let ds_abut = apply_abutments(
                    &ds_input.points,
                    local_abutments.clone(),
                    &abutment_data,
                    "DS",
                )?;
                let us_abut =
                    apply_abutments(&us_input.points, local_abutments, &abutment_data, "US")?;
                let (ds_ground, ds_has_abut) = ds_abut;
                let (us_ground, us_has_abut) = us_abut;
                let mut ds_face = if !ds_has_abut
                    && let Ok(face) = interior_straight(
                        &ds_input,
                        info,
                        &profiles,
                        local_piers.clone(),
                        &pier_data,
                        "DS",
                    )
                    && !face.has_pier_caps
                {
                    face
                } else {
                    interior(
                        &ds_input,
                        &ds_ground,
                        info,
                        &profiles,
                        local_piers.clone(),
                        &pier_data,
                        "DS",
                    )?
                };
                let mut us_face = if !us_has_abut
                    && let Ok(face) = interior_straight(
                        &us_input,
                        info,
                        &profiles,
                        local_piers.clone(),
                        &pier_data,
                        "US",
                    )
                    && !face.has_pier_caps
                {
                    face
                } else {
                    interior(
                        &us_input,
                        &us_ground,
                        info,
                        &profiles,
                        local_piers,
                        &pier_data,
                        "US",
                    )?
                };
                let (ds_soffit, us_soffit) = (ds_face.soffit, us_face.soffit);
                let lid_min = [ds_face.lid_min, us_face.lid_min];
                let face_ground_max = [ds_face.face_ground_max, us_face.face_ground_max];
                let pier_top_intervals = [
                    ds_face.pier_top_intervals.clone(),
                    us_face.pier_top_intervals.clone(),
                ];
                let pier_ground = [ds_face.pier_ground.clone(), us_face.pier_ground.clone()];
                let upstream_distance = floats(row, "Upstream Distance")?;
                let deck_width = floats(row, "Weir Width")?;
                let downstream_length = upstream.lengths[1] - upstream_distance - deck_width;
                let downstream_lengths = [downstream_length; 3];
                let outer_loss = |lengths, section: usize| -> Result<ReachLoss> {
                    Ok(ReachLoss {
                        lengths,
                        contraction: floats(&section_attributes[section], "Contr")?,
                        expansion: floats(&section_attributes[section], "Expan")?,
                        friction,
                    })
                };
                // Zero bridge coefficients are unset in the authored record. The
                // interior step then uses the upstream approach coefficients;
                // Bridge Hydraulics agrees only with that reading (B1 status).
                let authored = [floats(row, "BR Contraction")?, floats(row, "BR Expansion")?];
                let interior = if authored == [0.0, 0.0] {
                    [
                        floats(&section_attributes[us], "Contr")?,
                        floats(&section_attributes[us], "Expan")?,
                    ]
                } else {
                    authored
                };
                let losses = [
                    outer_loss(downstream_lengths, ds)?,
                    ReachLoss {
                        lengths: [deck_width; 3],
                        contraction: interior[0],
                        expansion: interior[1],
                        friction,
                    },
                    outer_loss([upstream_distance; 3], us)?,
                ];
                // Restrict the diagnostic to stages beneath the open-channel deck.
                let ceilings = [ds_soffit, ds_soffit, us_soffit, us_soffit].map(f32::next_down);
                let high = |face: &str| -> Result<f32> {
                    Ok(
                        profile(&profiles, info, &format!("{face} BR Weir Profile"))?
                            .iter()
                            .map(|p| p[1])
                            .fold(f32::NEG_INFINITY, f32::max),
                    )
                };
                let ground_top = |s: &Section| {
                    s.points
                        .iter()
                        .map(|p| p[1])
                        .fold(f32::NEG_INFINITY, f32::max)
                };
                let banks = |s: &Section, banks: [f32; 2]| -> Result<[f32; 2]> {
                    Ok([
                        ground_at(&s.points, banks[0])?,
                        ground_at(&s.points, banks[1])?,
                    ])
                };
                let ds_bank_profile = if ds_has_abut {
                    &ds_face.section
                } else {
                    &ds_input
                };
                let us_bank_profile = if us_has_abut {
                    &us_face.section
                } else {
                    &us_input
                };
                let bank_ground = [
                    banks(&downstream, downstream.banks)?,
                    banks(ds_bank_profile, ds_face.section.banks)?,
                    banks(us_bank_profile, us_face.section.banks)?,
                    banks(&upstream, upstream.banks)?,
                ];
                let top_ground = [
                    ground_top(&downstream),
                    ground_top(&ds_input),
                    ground_top(&us_input),
                    ground_top(&upstream),
                ];
                let deck = |face: &str| {
                    profile(&profiles, info, &format!("{face} BR Weir Profile")).map(<[_]>::to_vec)
                };
                let weir_c = floats(row, "Weir Coef")?;
                let weir_shape = match text(row, "Weir Shape")? {
                    "Broad Crested" => super::pressure::WeirShape::BroadCrested,
                    "Ogee" => super::pressure::WeirShape::Ogee {
                        design_head: floats(row, "Weir Design EG Head")?,
                    },
                    other => anyhow::bail!("unsupported bridge weir shape {other}"),
                };
                let max_flow = floats(row, "HTAB Max Flow")?;
                let us_deck = deck("US")?;
                let high_flow = HighFlow {
                    cd_pressure: floats(c, "Submerged Inlet-Outlet Cd")?,
                    cd_sluice: floats(c, "Submerged Inlet Cd")?,
                    max_submergence: floats(row, "Weir Max Submergence")?,
                    roadways: {
                        let mut us_r = super::pressure::Roadway::build(
                            &us_ground,
                            &us_input.manning,
                            &us_deck,
                            us_face.section.banks,
                            weir_c,
                        )
                        .with_shape(weir_shape);
                        let mut ds_r = super::pressure::Roadway::build(
                            &ds_ground,
                            &ds_input.manning,
                            &deck("DS")?,
                            ds_face.section.banks,
                            weir_c,
                        )
                        .with_shape(weir_shape);
                        let attach = |r: &mut super::pressure::Roadway,
                                      section: &Section,
                                      banks: [f32; 2]| {
                            if !section.ineffective.is_empty()
                                || section
                                    .levees
                                    .iter()
                                    .flatten()
                                    .any(|l| l.elevation.is_finite())
                            {
                                let mut pts: Vec<[f32; 2]> = Vec::new();
                                for sp in &r.spans {
                                    if pts.last() != Some(&[sp.left, sp.crest_left]) {
                                        pts.push([sp.left, sp.crest_left]);
                                    }
                                    pts.push([sp.right, sp.crest_right]);
                                }
                                r.section = Some(
                                    super::pressure::WeirSection::new(
                                        pts,
                                        &section.manning,
                                        banks,
                                        &section.ineffective,
                                        1.0,
                                    )
                                    .with_levees(section.levees),
                                );
                            }
                        };
                        attach(&mut us_r, &us_input, us_face.section.banks);
                        attach(&mut ds_r, &ds_input, ds_face.section.banks);
                        [us_r, ds_r]
                    },
                    max_flow,
                    eg_criteria: if integer(row, "Use EG for Pressure Criteria")? != 0 {
                        1.0
                    } else {
                        0.0
                    },
                };
                let authored_upstream_roadway = if max_flow.is_finite() && max_flow > 0.0 {
                    None
                } else {
                    let lid = profile(&profiles, info, "US BR Lid Profile")?;
                    high_flow.roadways[0].for_range(&us_ground, &us_deck, lid)
                };
                let (ds_high, us_high) = (high("DS")?, high("US")?);
                // field F of each face: the lowest deck elevation above the
                // ground.
                let deck_low = [
                    super::pressure::Roadway::deck_low(&ds_ground, &deck("DS")?),
                    super::pressure::Roadway::deck_low(&us_ground, &deck("US")?),
                ];
                let exposed_overbank_crest =
                    methods.high_energy && pier_free && !ds_has_abut && !us_has_abut;
                // Sloping Standard Step openings bounded by abutments on both
                // faces use the full visible deck/ground profile for overtopping.
                let use_compiled_crest = methods.high_energy
                    && ds_has_abut
                    && us_has_abut
                    && [&ds_face, &us_face].iter().all(|face| {
                        face.roof_polyline.is_some()
                            && !face.has_pier_caps
                            && face.section.ineffective.is_empty()
                    });
                let ds_crest = if use_compiled_crest {
                    visible_crest(&ds_ground, &deck("DS")?)
                } else {
                    bridge_face_crest(
                        &ds_ground,
                        &deck("DS")?,
                        &high_flow.roadways[1].spans,
                        exposed_overbank_crest && ds_face.roof_polyline.is_some()
                            || methods.high_energy && !downstream.ineffective.is_empty(),
                    )
                };
                let us_crest = if use_compiled_crest {
                    visible_crest(&us_ground, &us_deck)
                } else {
                    bridge_face_crest(
                        &us_ground,
                        &us_deck,
                        &high_flow.roadways[0].spans,
                        exposed_overbank_crest && us_face.roof_polyline.is_some()
                            || methods.high_energy && !upstream.ineffective.is_empty(),
                    )
                };
                if use_compiled_crest {
                    for face in [&mut ds_face, &mut us_face] {
                        for point in &mut face.open.points {
                            *point = point.map(text8);
                        }
                    }
                }
                let faces_above = [
                    FaceAbove::with_banks(
                        ds_face.tall.clone(),
                        ds_face.openings.clone(),
                        ds_soffit,
                        ds_high,
                        ds_crest.clone(),
                        ds_input.banks,
                    )
                    .with_roadway_levees(ds_input.levees)
                    .with_opening_controls(&ds_input)
                    .with_stage_ineffectives(methods.high_energy)
                    .with_roof(
                        &ds_face.section,
                        ds_face.roof_polyline,
                        ds_face.has_pier_caps,
                    )
                    .with_debris(ds_face.debris)
                    .with_compiled_roof_edges(
                        (use_compiled_crest || ds_face.clear_spans.len() > 1)
                            .then_some(pier_top_intervals[0].as_slice()),
                    ),
                    FaceAbove::with_banks(
                        us_face.tall.clone(),
                        us_face.openings.clone(),
                        us_soffit,
                        us_high,
                        us_crest.clone(),
                        us_input.banks,
                    )
                    .with_roadway_levees(us_input.levees)
                    .with_opening_controls(&us_input)
                    .with_stage_ineffectives(methods.high_energy)
                    .with_roof(
                        &us_face.section,
                        us_face.roof_polyline,
                        us_face.has_pier_caps,
                    )
                    .with_debris(us_face.debris)
                    .with_compiled_roof_edges(
                        (use_compiled_crest || us_face.clear_spans.len() > 1)
                            .then_some(pier_top_intervals[1].as_slice()),
                    ),
                ];
                let open_gaps = [
                    gaps_between_spans(&ds_face.clear_spans),
                    gaps_between_spans(&us_face.clear_spans),
                ];
                let open_faces_above = [
                    FaceAbove::with_banks(
                        ds_face.open.clone(),
                        ds_face.clear_spans.clone(),
                        ds_soffit,
                        ds_high,
                        ds_crest,
                        ds_input.banks,
                    )
                    .with_roadway_levees(ds_input.levees)
                    .with_opening_controls(&ds_input)
                    .with_stage_ineffectives(methods.high_energy)
                    .with_roof(&ds_face.open, ds_face.open_roof_polyline, false)
                    .with_compiled_roof_edges(
                        (use_compiled_crest || !open_gaps[0].is_empty())
                            .then_some(open_gaps[0].as_slice()),
                    ),
                    FaceAbove::with_banks(
                        us_face.open.clone(),
                        us_face.clear_spans.clone(),
                        us_soffit,
                        us_high,
                        us_crest,
                        us_input.banks,
                    )
                    .with_roadway_levees(us_input.levees)
                    .with_opening_controls(&us_input)
                    .with_stage_ineffectives(methods.high_energy)
                    .with_roof(&us_face.open, us_face.open_roof_polyline, false)
                    .with_compiled_roof_edges(
                        (use_compiled_crest || !open_gaps[1].is_empty())
                            .then_some(open_gaps[1].as_slice()),
                    ),
                ];
                let authored_check = floats(c, "Low Cord Weir Check")?;
                Ok(BridgeGeometry {
                    low_chord_check: if authored_check.is_finite() {
                        authored_check
                    } else {
                        us_soffit
                    },
                    deck_low,
                    lid_min,
                    face_ground_max,
                    pier_top_intervals,
                    faces_above,
                    open_faces_above,
                    high_flow,
                    authored_upstream_roadway,
                    hw_max: floats(row, "HTAB HW Max")?,
                    chords: [(ds_soffit, high("DS")?), (us_soffit, high("US")?)],
                    bank_ground,
                    top_ground,
                    tables: TableOptions::default(),
                    id: id.clone(),
                    methods,
                    wspro,
                    sections: [downstream, ds_face.section, us_face.section, upstream],
                    open_faces: [ds_face.open, us_face.open],
                    ceilings,
                    losses,
                    pier_ground,
                })
            })();
            Ok((id, result))
        })
        .collect()
}

pub(crate) fn pairs(file: &Hdf5File, name: &str) -> Result<Vec<[f32; 2]>> {
    let dataset = file.dataset(&format!("{STRUCTURES}/{name}"))?;
    ensure!(
        matches!(dataset.shape(), [_, 2]),
        "expected pairs in {name}"
    );
    Ok(dataset
        .read_array::<f32>()?
        .into_raw_vec_and_offset()
        .0
        .chunks_exact(2)
        .map(|pair| [pair[0], pair[1]])
        .collect())
}

pub(crate) fn profile<'a>(
    data: &'a [[f32; 2]],
    row: &Record,
    name: &str,
) -> Result<&'a [[f32; 2]]> {
    slice(
        data,
        [
            integer(row, &format!("{name} (Index)"))?,
            integer(row, &format!("{name} (Count)"))?,
        ],
    )
}

fn bridge_face_input<'a>(
    approach: &'a Section,
    attributes: &Record,
    info: &Record,
    profiles: &[[f32; 2]],
    manning: &[[f32; 2]],
    face: &str,
) -> Result<Cow<'a, Section>> {
    let points = profile(profiles, info, &format!("{face} BR Profile"))?;
    let roughness_name = format!("{face} BR Mann");
    let roughness = if integer(info, &format!("{roughness_name} (Count)")).unwrap_or(0) > 0 {
        profile(manning, info, &roughness_name)?
    } else {
        &[]
    };
    let banks = std::array::from_fn(|index| {
        let side = ["Left", "Right"][index];
        floats(attributes, &format!("BR {face} {side} Bank"))
            .ok()
            .filter(|v| v.is_finite() && *v < f32::MAX)
            .unwrap_or(approach.banks[index])
    });
    if points.is_empty() && roughness.is_empty() && banks == approach.banks {
        return Ok(Cow::Borrowed(approach));
    }
    let mut section = approach.clone();
    if !points.is_empty() {
        section.points = points.to_vec();
    }
    if !roughness.is_empty() {
        section.manning = roughness.to_vec();
    }
    section.banks = banks;
    Ok(Cow::Owned(section))
}

fn interior<'a>(
    approach: &Section,
    ground: &[[f32; 2]],
    info: &Record,
    profiles: &[[f32; 2]],
    piers: impl Iterator<Item = &'a Record> + Clone,
    pier_data: &[[f32; 2]],
    face: &str,
) -> Result<Face> {
    ensure!(
        integer(info, &format!("{face} XS Profile (Count)"))? == 0,
        "bridge face has an explicit XS ground profile override"
    );
    let lid = profile(profiles, info, &format!("{face} BR Lid Profile"))?;
    let ClippedOpening {
        ground: open_ground,
        lid: open_lid,
        spans: clear_spans,
    } = clip_opening_to_ground_and_lid(ground, lid)?;
    let left = open_ground[0][0];
    let right = open_ground[open_ground.len() - 1][0];
    let soffit = open_lid
        .iter()
        .map(|p| p[1])
        .fold(f32::NEG_INFINITY, f32::max);
    let is_flat_horizontal = clear_spans.len() == 1 && is_flat_horizontal_lid(&open_lid);
    ensure!(
        left < right
            && ground.first().is_some_and(|p| p[0] <= left)
            && ground.last().is_some_and(|p| p[0] >= right),
        "bridge opening is outside the approach profile"
    );

    let mut debris = Vec::new();
    for pier in piers.clone() {
        if integer(pier, "Use Debris")? == 0 {
            continue;
        }
        let station = floats(pier, &format!("{face} Station"))?;
        if left < station && station < right {
            let width = floats(pier, "Debris Width")?;
            let height = floats(pier, "Debris Height")?;
            if width.is_finite() && width > 0.0 && height.is_finite() && height > 0.0 {
                let top = eval_poly_side(&open_lid, station, true)
                    .context("debris is outside the lid")?;
                debris.push(FloatingDebris {
                    left: station - width * 0.5,
                    right: station + width * 0.5,
                    height,
                    top,
                });
            }
        }
    }
    let mut compiled = apply_piers_two_pass(&open_ground, &open_lid, piers, pier_data, face)?;
    if clear_spans.len() > 1 {
        // A buried part of the soffit separates passages within the same bridge.
        // Treat these gaps as closed even where ground rises well above the lid.
        let mut closed = gaps_between_spans(&clear_spans);
        closed.append(&mut compiled.pier_top_intervals);
        closed.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (left, right) in closed {
            if let Some(last) = compiled.pier_top_intervals.last_mut()
                && left <= last.1
            {
                last.1 = last.1.max(right);
            } else {
                compiled.pier_top_intervals.push((left, right));
            }
        }
    }

    // Open spans between pier-top suppression intervals (used by the flat-lid FaceAbove path).
    let mut openings = Vec::new();
    let mut cursor = left;
    for &(a, b) in &compiled.pier_top_intervals {
        if a > cursor {
            openings.push((cursor, a));
        }
        if b > cursor {
            cursor = b;
        }
    }
    if cursor < right {
        openings.push((cursor, right));
    }
    if openings.is_empty() {
        openings.push((left, right));
    }

    let make_section = |pts: Vec<[f32; 2]>, label: &str| -> Result<Section> {
        let mut result = approach.clone();
        result.id = format!("{} {face} bridge face{label}", approach.id);
        let first = pts[0][0];
        let last = pts[pts.len() - 1][0];
        result.banks = approach.banks.map(|bank| bank.clamp(first, last));
        // Approach levees outside [left, right] have no landward terrain inside
        // the clipped opening and do not block flow through the opening.
        result.levees = approach
            .levees
            .map(|entry| entry.filter(|levee| first <= levee.station && levee.station <= last));
        result.points = pts;
        // Each opening abutment drop wets independently once water rises above
        // that end's ground contact.
        result.walls_above_both_ends = false;
        stamp_opening_obstructions(&mut result)?;
        Ok(result)
    };

    let face_section = make_section(compiled.ground_with_piers.clone(), "")?;
    let open_section = make_section(open_ground.clone(), " without piers")?;
    // For pure flat horizontal lids without pier caps, preserve tall vertical pier
    // columns (to 1e6) so above-soffit pier columns stay dry in FaceAbove.
    let tall_section = if is_flat_horizontal && !compiled.has_cap {
        let mut pts = Vec::new();
        for (k, &(a, b)) in openings.iter().enumerate() {
            if k > 0 {
                pts.push([a, 1.0e6]);
            }
            let span = clip_polyline_x(&open_ground, a, b);
            pts.extend(span);
            if k + 1 < openings.len() {
                pts.push([b, 1.0e6]);
            }
        }
        make_section(pts, " pier columns")?
    } else {
        face_section.clone()
    };

    let lid_min = compiled
        .lid_with_piers
        .iter()
        .map(|p| p[1])
        .fold(soffit, f32::min);
    let face_ground_max = face_section
        .points
        .iter()
        .map(|p| p[1])
        .fold(f32::NEG_INFINITY, f32::max);
    let roof_polyline = if is_flat_horizontal && !compiled.has_cap && debris.is_empty() {
        None
    } else {
        Some(compiled.lid_with_piers)
    };
    let open_roof_polyline = if is_flat_horizontal && debris.is_empty() {
        None
    } else {
        Some(open_lid)
    };

    Ok(Face {
        section: face_section,
        open: open_section,
        tall: tall_section,
        clear_spans,
        openings,
        soffit,
        roof_polyline,
        open_roof_polyline,
        has_pier_caps: compiled.has_cap,
        debris,
        pier_top_intervals: compiled.pier_top_intervals,
        pier_ground: compiled.pier_ground,
        lid_min,
        face_ground_max,
    })
}

fn stamp_opening_obstructions(section: &mut Section) -> Result<()> {
    let first = section.points[0][0];
    let last = section.points[section.points.len() - 1][0];
    let blocks: Vec<_> = section
        .obstructions
        .drain(..)
        .filter_map(|mut block| {
            block.left = block.left.max(first);
            block.right = block.right.min(last);
            (block.left < block.right).then_some(block)
        })
        .collect();
    if let Some(points) = crate::hydraulic::stamp_obstructions(&section.points, &blocks)? {
        section.points = points;
    }
    Ok(())
}

/// Apply all authored abutments (`npts > 1`) for `face` ("US" / "DS") onto `ground`
/// via upper-envelope merge. Returns the merged ground and whether any abutment applied.
fn apply_abutments<'a>(
    ground: &[[f32; 2]],
    abutments: impl Iterator<Item = &'a Record>,
    abutment_data: &[[f32; 2]],
    face: &str,
) -> Result<(Vec<[f32; 2]>, bool)> {
    let mut merged = ground.to_vec();
    let mut applied = false;
    for abut in abutments {
        let pts = profile(abutment_data, abut, &format!("{face} Profile"))?;
        if pts.len() > 1 {
            merged = merge_abutment(&merged, pts);
            applied = true;
        }
    }
    Ok((merged, applied))
}

fn merge_abutment(ground: &[[f32; 2]], abutment: &[[f32; 2]]) -> Vec<[f32; 2]> {
    // A covered abutment end does not subdivide the ground. Preserve authored
    // ground knots, contact points and visible vertical steps.
    let covered_end = |station: f32, inward_from_right| {
        (!ground.iter().any(|point| point[0] == station)
            && eval_poly_side(ground, station, inward_from_right)
                .zip(eval_poly_side(abutment, station, inward_from_right))
                .is_some_and(|(bed, fill)| bed > fill))
        .then_some(station)
    };
    let hidden_ends = [
        covered_end(abutment[0][0], true),
        covered_end(abutment[abutment.len() - 1][0], false),
    ];
    let mut merged = poly_merge_envelope(ground, abutment, true, true);
    merged.retain(|point| !hidden_ends.contains(&Some(point[0])));
    merged
}

struct PierFace {
    left: f32,
    right: f32,
    base: f32,
    top: f32,
    cap: Option<PierCap>,
}

struct PierCap {
    left: f32,
    right: f32,
    vertices: Vec<[f32; 2]>,
}

impl PierFace {
    fn from_profile(center: f32, points: &[[f32; 2]], soffit: f32, sloped: bool) -> Result<Self> {
        let [first, .., last] = points else {
            anyhow::bail!("pier profile requires two elevations");
        };
        let width = first[0];
        ensure!(
            center.is_finite() && width.is_finite() && width > 0.0,
            "invalid pier station or width"
        );
        let mut pier = Self {
            left: center - width / 2.0,
            right: center + width / 2.0,
            base: first[1],
            top: last[1],
            cap: None,
        };
        if points.len() == 2 && first[0] == last[0] && (sloped || last[1] >= soffit) {
            return Ok(pier);
        }
        let mut profile = points.to_vec();
        profile.dedup();
        ensure!(
            !sloped
                && last[1] >= soffit
                && profile.iter().flatten().all(|value| value.is_finite())
                && profile
                    .windows(2)
                    .all(|p| p[0][1] < p[1][1] && p[0][0] <= p[1][0]),
            "pier requires a prismatic stem and a widening cap under a horizontal soffit"
        );
        let flare = profile
            .iter()
            .position(|p| p[0] > width)
            .context("pier profile does not widen")?;
        pier.top = profile[flare - 1][1];
        ensure!(pier.top < soffit, "pier widens above the soffit");
        let limit = profile.partition_point(|p| p[1] < soffit);
        let before = profile[limit - 1];
        let after = profile[limit];
        let soffit_width = if after[1] == soffit {
            after[0]
        } else {
            super::table::ip(before[1], before[0], after[1], after[0], soffit)
        };
        let mut cap = profile[flare - 1..limit].to_vec();
        cap.push([soffit_width, soffit]);
        ensure!(
            cap.windows(2).all(|p| p[0][0] < p[1][0]),
            "pier cap requires a strictly widening outline up to the soffit"
        );
        let vertices = cap
            .iter()
            .rev()
            .map(|&[w, z]| [center - w / 2.0, z])
            .chain(cap.iter().map(|&[w, z]| [center + w / 2.0, z]))
            .collect();
        pier.cap = Some(PierCap {
            left: center - soffit_width / 2.0,
            right: center + soffit_width / 2.0,
            vertices,
        });
        Ok(pier)
    }
}

fn edge_ground(profile: &[[f32; 2]], station: f32) -> Result<f32> {
    let ground = ground_at(profile, station)?;
    Ok(rounded_edge_ground(profile, station, ground))
}

/// Exact single-straight-soffit fast path preserving `.x01` 8-character station/elevation
/// rounding for non-abutment, single-tier-pier bridge openings.
fn interior_straight<'a>(
    approach: &Section,
    info: &Record,
    profiles: &[[f32; 2]],
    piers: impl Iterator<Item = &'a Record>,
    pier_data: &[[f32; 2]],
    face: &str,
) -> Result<Face> {
    ensure!(
        integer(info, &format!("{face} BR Profile (Count)"))? == 0
            && integer(info, &format!("{face} XS Profile (Count)"))? == 0,
        "bridge face has an explicit ground profile"
    );
    let lid = profile(profiles, info, &format!("{face} BR Lid Profile"))?;
    let (left_edge, right_edge, roof, ground_clipped) = match lid {
        [_, a, b, c, d, _] if a[0] == b[0] && c[0] == d[0] && a[1] < b[1] && d[1] < c[1] => {
            (*a, *d, [*b, *c], false)
        }
        [a, b] if a[1].is_finite() && b[1].is_finite() => {
            let (left, right) = ground_clipped_opening(&approach.points, *a, *b)?;
            let elevation = |x| super::table::ip(a[0], a[1], b[0], b[1], x);
            (
                left,
                right,
                [
                    [left[0], elevation(left[0])],
                    [right[0], elevation(right[0])],
                ],
                true,
            )
        }
        [a, b, c, d, _] if a[0] == b[0] && c[0] == d[0] && a[1] < b[1] && d[1] < c[1] => {
            (*a, *d, [*b, *c], false)
        }
        [_, a, b, c, d] if a[0] == b[0] && c[0] == d[0] && a[1] < b[1] && d[1] < c[1] => {
            (*a, *d, [*b, *c], false)
        }
        _ => anyhow::bail!("bridge face requires a single straight soffit"),
    };
    let left = left_edge[0];
    let right = right_edge[0];
    let [a, b] = roof;
    let soffit = a[1].max(b[1]);
    let sloped = a[1] != b[1];
    let roof_at = |x: f32| a[1] + (x - a[0]) * (b[1] - a[1]) / (b[0] - a[0]);
    ensure!(
        left < right
            && approach.points.first().is_some_and(|p| p[0] <= left)
            && approach.points.last().is_some_and(|p| p[0] >= right),
        "bridge opening is outside the approach profile"
    );
    ensure!(
        approach.levees.iter().all(Option::is_none),
        "bridge face has levee inputs"
    );
    if sloped {
        let inside = |a: f32, b: f32| left < b && a < right;
        ensure!(
            approach
                .ineffective
                .iter()
                .all(|b| !inside(b.left, b.right))
                && approach
                    .obstructions
                    .iter()
                    .all(|b| !inside(b.left, b.right))
                && approach.pilot.is_none(),
            "sloped soffit has an ineffective-flow area, obstruction, or pilot channel in the opening"
        );
    }
    let mut openings = Vec::new();
    let mut piles = Vec::new();
    for pier in piers {
        ensure!(integer(pier, "Use Debris")? == 0, "pier debris");
        let points = profile(pier_data, pier, &format!("{face} Profile"))?;
        let center = floats(pier, &format!("{face} Station"))?;
        let pile = PierFace::from_profile(center, points, soffit, sloped)?;
        if let Some(cap) = &pile.cap
            && (cap.right <= left || cap.left >= right)
        {
            continue;
        }
        piles.push(pile);
    }
    piles.sort_by(|a, b| a.left.total_cmp(&b.left));
    let mut start = left;
    let mut pier_ground = Vec::new();
    for pier in &piles {
        let (a, b) = (pier.left, pier.right);
        let mut line = vec![[a, ground_at(&approach.points, a)?]];
        line.extend(
            approach
                .points
                .iter()
                .filter(|p| a < p[0] && p[0] < b)
                .copied(),
        );
        line.push([b, ground_at(&approach.points, b)?]);
        pier_ground.push(line);
    }
    let mut cap_roof = vec![[left, soffit]];
    let mut cap_end = left;
    for pier in &piles {
        let PierFace {
            left: a,
            right: b,
            base,
            top,
            cap,
        } = pier;
        let (a, b, base, top) = (*a, *b, *base, *top);
        ensure!(
            a > start && b < right,
            "overlapping or out-of-opening piers"
        );
        let a_ground = ground_at(&approach.points, a)?;
        let b_ground = ground_at(&approach.points, b)?;
        ensure!(
            !sloped || (top >= a_ground && top >= b_ground),
            "sloped-soffit pier ends below the face ground"
        );
        let bed = a_ground.min(b_ground);
        let lowest = approach
            .points
            .iter()
            .filter(|p| a < p[0] && p[0] < b)
            .map(|p| p[1])
            .fold(bed, f32::min);
        ensure!(base <= lowest, "pier is suspended above ground");
        if let Some(cap) = cap {
            ensure!(
                cap.left > cap_end && cap.right < right,
                "pier cap overlaps another pier or the opening ends"
            );
            let highest = approach
                .points
                .iter()
                .filter(|p| cap.left < p[0] && p[0] < cap.right)
                .map(|p| p[1])
                .fold(
                    ground_at(&approach.points, cap.left)?
                        .max(ground_at(&approach.points, cap.right)?),
                    f32::max,
                );
            ensure!(top > highest, "pier cap intersects the ground");
            cap_roof.extend(cap.vertices.iter().copied());
            cap_end = cap.right;
        } else {
            ensure!(a > cap_end, "pier cap overlaps another pier");
            cap_end = b;
        }
        openings.push((start, a));
        start = b;
    }
    openings.push((start, right));
    if cap_roof.len() == 1 {
        cap_roof.clear();
    } else {
        cap_roof.push([right, soffit]);
    }
    // Ground-clipped flat spans with interior pier walls take their terminal
    // wall contacts from the clipped ground. Authored straight profiles retain
    // their existing property-table convention.
    let clipped_flat_pier_span = ground_clipped && !sloped && !piles.is_empty();
    let build = |openings: &[(f32, f32)], label: &str, wall_top: f32| -> Result<Section> {
        let mut result = approach.clone();
        result.id = format!("{} {face} bridge face{label}", approach.id);
        result.banks = approach.banks.map(|bank| bank.clamp(left, right));
        result.points.clear();
        result.walls_above_both_ends = !clipped_flat_pier_span;
        let pier_wall = |x: f32, i: usize| {
            if wall_top == soffit && sloped {
                text8(roof_at(x).min(piles[i].top))
            } else if wall_top == soffit && piles[i].cap.is_some() {
                piles[i].top
            } else {
                wall_top
            }
        };
        for (k, &(a, b)) in openings.iter().enumerate() {
            if k > 0 {
                result.points.push([a, pier_wall(a, k - 1)]);
            }
            let bed = if ground_clipped && a == left_edge[0] {
                left_edge[1]
            } else {
                edge_ground(&approach.points, a)?
            };
            result.points.push([a, bed]);
            let first = approach.points.partition_point(|p| p[0] <= a);
            let last = approach.points.partition_point(|p| p[0] < b);
            result
                .points
                .extend_from_slice(&approach.points[first..last]);
            let bed = if ground_clipped && b == right_edge[0] {
                right_edge[1]
            } else {
                edge_ground(&approach.points, b)?
            };
            result.points.push([b, bed]);
            if k + 1 < openings.len() {
                result.points.push([b, pier_wall(b, k)]);
            }
        }
        Ok(result)
    };
    let section = build(&openings, "", soffit)?;
    let open = build(&[(left, right)], " without piers", soffit)?;
    let tall = build(&openings, " pier columns", 1.0e6)?;
    let has_pier_caps = !cap_roof.is_empty();
    let roof_polyline = if has_pier_caps {
        Some(cap_roof)
    } else if sloped {
        Some(roof.to_vec())
    } else {
        None
    };
    let open_roof_polyline = sloped.then(|| roof.to_vec());
    let face_ground_max = left_edge[1]
        .max(inward_ground(&approach.points, left, ground_clipped)?)
        .max(right_edge[1].max(ground_at(&approach.points, right)?))
        .min(soffit);
    let lid_min = if clipped_flat_pier_span {
        section.points[0][1]
            .min(section.points[section.points.len() - 1][1])
            .min(a[1])
            .min(b[1])
    } else {
        face_ground_max
    };
    Ok(Face {
        section,
        open,
        tall,
        clear_spans: vec![(left, right)],
        openings,
        soffit,
        roof_polyline,
        open_roof_polyline,
        has_pier_caps,
        debris: Vec::new(),
        pier_top_intervals: Vec::new(),
        pier_ground,
        lid_min,
        face_ground_max,
    })
}

/// Evaluate a polyline at station `x` from the right (`x+`) or left (`x-`),
/// returning `None` outside `[poly[0][0], poly[last][0]]`.
fn eval_poly_side(poly: &[[f32; 2]], x: f32, right_side: bool) -> Option<f32> {
    if poly.is_empty() || x < poly[0][0] || x > poly[poly.len() - 1][0] {
        return None;
    }
    if right_side {
        let i = poly.partition_point(|p| p[0] <= x);
        if i == 0 {
            return Some(poly[0][1]);
        }
        if i < poly.len() {
            let p0 = poly[i - 1];
            let p1 = poly[i];
            if p0[0] == x {
                return Some(p0[1]);
            }
            return Some(super::table::ip(p0[0], p0[1], p1[0], p1[1], x));
        }
        Some(poly[poly.len() - 1][1])
    } else {
        let i = poly.partition_point(|p| p[0] < x);
        if i == 0 {
            return Some(poly[0][1]);
        }
        if i >= poly.len() {
            return Some(poly[poly.len() - 1][1]);
        }
        let p0 = poly[i - 1];
        let p1 = poly[i];
        if p1[0] == x {
            return Some(p1[1]);
        }
        Some(super::table::ip(p0[0], p0[1], p1[0], p1[1], x))
    }
}

/// Clip a monotonic-station polyline to `[left, right]`, preserving interior vertical
/// jumps and evaluating exact inward-facing endpoint elevations.
fn clip_polyline_x(poly: &[[f32; 2]], left: f32, right: f32) -> Vec<[f32; 2]> {
    let mut out = Vec::new();
    if poly.is_empty() || left > right {
        return out;
    }
    if let Some(zl) = eval_poly_side(poly, left, true) {
        out.push([left, zl]);
    }
    for &p in poly {
        if p[0] > left && p[0] < right && out.last().is_none_or(|&last| last != p) {
            out.push(p);
        }
    }
    if let Some(zr) = eval_poly_side(poly, right, false) {
        let end = [right, zr];
        if out.last().is_none_or(|&last| last != end) {
            out.push(end);
        }
    }
    out
}

/// A roadway ends at its authored station. The bridge face keeps any exposed
/// approach ground beyond that station, including the vertical transition
/// between the roadway and the ground.
fn bridge_face_crest(
    ground: &[[f32; 2]],
    deck: &[[f32; 2]],
    spans: &[super::pressure::Span],
    keep_exposed_ground: bool,
) -> Vec<super::pressure::Span> {
    let [left, .., right] = deck else {
        return spans.to_vec();
    };
    let has_exposed_ground = ground
        .iter()
        .any(|&[x, z]| (x < left[0] && z < left[1]) || (x > right[0] && z < right[1]));
    if !keep_exposed_ground || !has_exposed_ground {
        return spans.to_vec();
    }

    visible_crest(ground, deck)
}

fn visible_crest(ground: &[[f32; 2]], deck: &[[f32; 2]]) -> Vec<super::pressure::Span> {
    poly_merge_envelope(ground, deck, true, true)
        .windows(2)
        .map(|w| super::pressure::Span {
            left: text8(w[0][0]),
            right: text8(w[1][0]),
            crest_left: text8(w[0][1]),
            crest_right: text8(w[1][1]),
        })
        .filter(|span| span.left < span.right)
        .collect()
}

/// Exact 1D polyline envelope merge:
/// - `upper = true`:  upper envelope `max(a, b)`
/// - `upper = false`: lower envelope `min(a, b)`
/// - `keep_outside_a = true`: retains `a` outside `[b_min, b_max]`, inserting vertical
///   step vertices at `b_min`/`b_max` when `b` stands above/below `a`.
/// - `keep_outside_a = false`: clips `a` to the overlap with `b`.
fn poly_merge_envelope(
    a: &[[f32; 2]],
    b: &[[f32; 2]],
    upper: bool,
    keep_outside_a: bool,
) -> Vec<[f32; 2]> {
    if a.is_empty() {
        return Vec::new();
    }
    if b.len() < 2 {
        return a.to_vec();
    }
    let b_min = b[0][0];
    let b_max = b[b.len() - 1][0];
    let a_min = a[0][0];
    let a_max = a[a.len() - 1][0];
    let x_lo = if keep_outside_a {
        a_min
    } else {
        a_min.max(b_min)
    };
    let x_hi = if keep_outside_a {
        a_max
    } else {
        a_max.min(b_max)
    };
    if x_lo > x_hi {
        return if keep_outside_a {
            a.to_vec()
        } else {
            Vec::new()
        };
    }

    let mut xs: Vec<f32> = Vec::with_capacity(a.len() + b.len() + 8);
    xs.push(x_lo);
    xs.push(x_hi);
    for p in a.iter().chain(b.iter()) {
        if p[0] >= x_lo && p[0] <= x_hi {
            xs.push(p[0]);
        }
    }
    for sa in a.windows(2) {
        if sa[0][0] == sa[1][0] {
            continue;
        }
        for sb in b.windows(2) {
            if sb[0][0] == sb[1][0] {
                continue;
            }
            let lo = sa[0][0].max(sb[0][0]).max(x_lo);
            let hi = sa[1][0].min(sb[1][0]).min(x_hi);
            if lo >= hi {
                continue;
            }
            let da_lo = super::table::ip(sa[0][0], sa[0][1], sa[1][0], sa[1][1], lo)
                - super::table::ip(sb[0][0], sb[0][1], sb[1][0], sb[1][1], lo);
            let da_hi = super::table::ip(sa[0][0], sa[0][1], sa[1][0], sa[1][1], hi)
                - super::table::ip(sb[0][0], sb[0][1], sb[1][0], sb[1][1], hi);
            if (da_lo < 0.0 && da_hi > 0.0) || (da_lo > 0.0 && da_hi < 0.0) {
                let x = super::table::ip(da_lo, lo, da_hi, hi, 0.0);
                if x > lo && x < hi {
                    xs.push(x);
                }
            }
        }
    }
    xs.sort_by(f32::total_cmp);
    xs.dedup();

    let pick = |za: f32, zb: Option<f32>| match zb {
        Some(zb) => {
            if upper {
                za.max(zb)
            } else {
                za.min(zb)
            }
        }
        None => za,
    };

    let mut out: Vec<[f32; 2]> = Vec::with_capacity(xs.len() * 2);
    let push_pt = |out: &mut Vec<[f32; 2]>, x: f32, z: f32| {
        if out.last().is_none_or(|&last| last[0] != x || last[1] != z) {
            out.push([x, z]);
        }
    };
    let has_vertex = |profile: &[[f32; 2]], x| {
        let i = profile.partition_point(|p| p[0] < x);
        profile.get(i).is_some_and(|p| p[0] == x)
    };
    for (idx, &x) in xs.iter().enumerate() {
        // Keep intersections and visible source vertices. A knot in a
        // covered profile does not subdivide the profile above it.
        if idx > 0 && idx + 1 < xs.len() && x != b_min && x != b_max {
            let vertex_a = has_vertex(a, x);
            let vertex_b = has_vertex(b, x);
            if vertex_a != vertex_b {
                let visible = [false, true].into_iter().any(|right| {
                    let za = eval_poly_side(a, x, right);
                    let zb = eval_poly_side(b, x, right);
                    match za.zip(zb) {
                        Some((za, zb)) => {
                            let selected = pick(za, Some(zb));
                            if vertex_a {
                                selected == za
                            } else {
                                selected == zb
                            }
                        }
                        None => {
                            if vertex_a {
                                za.is_some()
                            } else {
                                zb.is_some()
                            }
                        }
                    }
                });
                if !visible {
                    continue;
                }
            }
        }
        let in_b_left = x > b_min && x <= b_max;
        let in_b_right = x >= b_min && x < b_max;
        if idx > 0
            && let Some(za_l) = eval_poly_side(a, x, false)
        {
            let zb_l = in_b_left.then(|| eval_poly_side(b, x, false)).flatten();
            push_pt(&mut out, x, pick(za_l, zb_l));
        }
        if idx + 1 < xs.len()
            && let Some(za_r) = eval_poly_side(a, x, true)
        {
            let zb_r = in_b_right.then(|| eval_poly_side(b, x, true)).flatten();
            push_pt(&mut out, x, pick(za_r, zb_r));
        }
    }
    poly_clean_collinear(&mut out);
    out
}

/// Remove redundant intermediate vertices along duplicate or monotonic vertical runs.
fn poly_clean_collinear(pts: &mut Vec<[f32; 2]>) {
    let mut i = 1;
    while i + 1 < pts.len() {
        let [a, b, c] = [pts[i - 1], pts[i], pts[i + 1]];
        if a[0] == b[0]
            && b[0] == c[0]
            && ((a[1] <= b[1] && b[1] <= c[1]) || (a[1] >= b[1] && b[1] >= c[1]))
        {
            pts.remove(i);
            continue;
        }
        if a[0] == b[0] && a[1] == b[1] {
            pts.remove(i);
            continue;
        }
        i += 1;
    }
}

struct ClippedOpening {
    ground: Vec<[f32; 2]>,
    lid: Vec<[f32; 2]>,
    spans: Vec<(f32, f32)>,
}

fn gaps_between_spans(spans: &[(f32, f32)]) -> Vec<(f32, f32)> {
    spans
        .windows(2)
        .map(|pair| (pair[0].1, pair[1].0))
        .collect()
}

/// Clip the lid to the first and last point of positive clearance. Intervening
/// closed terrain stays in the profile, with the open passages recorded separately.
fn clip_opening_to_ground_and_lid(
    ground: &[[f32; 2]],
    raw_lid: &[[f32; 2]],
) -> Result<ClippedOpening> {
    ensure!(
        raw_lid.len() >= 2,
        "bridge lid requires at least two points"
    );
    ensure!(!ground.is_empty(), "empty bridge approach");
    // Replace unset sentinel elevations with -1000.0 before envelope intersection.
    let lid: Vec<[f32; 2]> = raw_lid
        .iter()
        .map(|&[x, z]| {
            [
                x,
                if !z.is_finite() || z > 1.0e37 {
                    -1000.0
                } else {
                    z
                },
            ]
        })
        .collect();
    let upper = poly_merge_envelope(ground, &lid, true, true);
    let x_start = ground[0][0].max(lid[0][0]);
    let x_end = ground[ground.len() - 1][0].min(lid[lid.len() - 1][0]);
    let mut xs: Vec<f32> = ground
        .iter()
        .chain(lid.iter())
        .chain(upper.iter())
        .map(|p| p[0])
        .filter(|&x| x >= x_start && x <= x_end)
        .collect();
    xs.sort_by(f32::total_cmp);
    xs.dedup();
    let eval_mid = |poly: &[[f32; 2]], xm: f32| -> f32 {
        let i = poly
            .partition_point(|p| p[0] <= xm)
            .clamp(1, poly.len() - 1);
        super::table::ip(poly[i - 1][0], poly[i - 1][1], poly[i][0], poly[i][1], xm)
    };
    let mut open_spans: Vec<(f32, f32)> = Vec::new();
    for w in xs.windows(2) {
        if w[0] < w[1] {
            let xm = 0.5 * (w[0] + w[1]);
            if eval_mid(&lid, xm) > eval_mid(ground, xm) {
                if let Some(last) = open_spans.last_mut()
                    && last.1 == w[0]
                {
                    last.1 = w[1];
                } else {
                    open_spans.push((w[0], w[1]));
                }
            }
        }
    }
    let left = open_spans
        .first()
        .context("no opening below the bridge lid")?
        .0;
    let right = open_spans[open_spans.len() - 1].1;
    let mut open_ground = clip_polyline_x(ground, left, right);
    for (left, right) in gaps_between_spans(&open_spans) {
        // Preserve the ground cuts used to exclude each closed gap when
        // evaluating the opening width and the hydraulic-depth reference.
        for station in [left, right] {
            let i = open_ground.partition_point(|p| p[0] < station);
            if open_ground.get(i).is_some_and(|p| p[0] != station)
                && let Some(z) = eval_poly_side(ground, station, true)
            {
                open_ground.insert(i, [station, z]);
            }
        }
    }
    let mut open_lid = clip_polyline_x(&lid, left, right);
    // At a computed crossing, the ground and lid share one endpoint.
    // Reinterpolating the lid after the station has rounded can separate them.
    if left > ground[0][0] && !lid.iter().any(|p| p[0] == left) {
        open_lid[0] = open_ground[0];
    }
    if right < ground[ground.len() - 1][0] && !lid.iter().any(|p| p[0] == right) {
        let end = open_lid.len() - 1;
        open_lid[end] = open_ground[open_ground.len() - 1];
    }
    // Drop lid endpoints vertically to abutment/ground elevation when the lid stands above ground.
    if let (Some(g0), Some(l0)) = (open_ground.first(), open_lid.first())
        && l0[1] > g0[1]
    {
        open_lid.insert(0, *g0);
    }
    if let (Some(gn), Some(ln)) = (open_ground.last(), open_lid.last())
        && ln[1] > gn[1]
    {
        open_lid.push(*gn);
    }
    Ok(ClippedOpening {
        ground: open_ground,
        lid: open_lid,
        spans: open_spans,
    })
}

struct CompiledPiers {
    ground_with_piers: Vec<[f32; 2]>,
    lid_with_piers: Vec<[f32; 2]>,
    has_cap: bool,
    pier_top_intervals: Vec<(f32, f32)>,
    pier_ground: Vec<Vec<[f32; 2]>>,
}

/// Two-pass bridge pier compiler supporting prismatic, narrowing stepped, tapered,
/// and widening-cap piers:
/// - Pass 1 merges monotonic/narrowing stems (clipped downward to lid) upward onto ground.
/// - Pass 2 merges widening caps in reverse elevation order (clipped upward to ground) downward onto lid.
/// - Post-cleanup enforces monotonic stations and drops redundant sub-0.01 vertices.
fn apply_piers_two_pass<'a>(
    open_ground: &[[f32; 2]],
    open_lid: &[[f32; 2]],
    piers: impl Iterator<Item = &'a Record>,
    pier_data: &[[f32; 2]],
    face: &str,
) -> Result<CompiledPiers> {
    let mut raw_piers: Vec<(f32, Vec<[f32; 2]>)> = Vec::new();
    for pier in piers {
        let pts = profile(pier_data, pier, &format!("{face} Profile"))?;
        if pts.is_empty() {
            continue;
        }
        let center = floats(pier, &format!("{face} Station"))?;
        ensure!(
            center.is_finite()
                && pts
                    .iter()
                    .all(|p| p[0].is_finite() && p[0] >= 0.0 && p[1].is_finite()),
            "invalid pier station or profile"
        );
        raw_piers.push((center, pts.to_vec()));
    }
    compile_piers_from_raw(open_ground, open_lid, raw_piers)
}

fn compile_piers_from_raw(
    open_ground: &[[f32; 2]],
    open_lid: &[[f32; 2]],
    mut raw_piers: Vec<(f32, Vec<[f32; 2]>)>,
) -> Result<CompiledPiers> {
    raw_piers.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut out_ground = open_ground.to_vec();
    let mut out_lid = open_lid.to_vec();
    let mut has_cap = false;
    let mut pier_ground = Vec::new();

    // 1-based index of the first point where width[k] > width[k - 1], else 0.
    let cap_index = |pts: &[[f32; 2]]| -> usize {
        for k in 1..pts.len() {
            if pts[k][0] > pts[k - 1][0] {
                return k + 1;
            }
        }
        0
    };

    // Pass 1: Stems -> Ground (clipped downward against lid).
    for (center, pts) in &raw_piers {
        let cap_idx = cap_index(pts);
        let n_stem = if cap_idx != 0 { cap_idx - 1 } else { pts.len() };
        if n_stem == 0 {
            continue;
        }
        let mut stem = Vec::with_capacity(2 * n_stem);
        for &[w, z] in &pts[..n_stem] {
            stem.push([center - w * 0.5, z]);
        }
        for &[w, z] in pts[..n_stem].iter().rev() {
            stem.push([center + w * 0.5, z]);
        }
        let (a, b) = (stem[0][0], stem[stem.len() - 1][0]);
        if b > open_ground[0][0] && a < open_ground[open_ground.len() - 1][0] {
            let ca = a.max(open_ground[0][0]);
            let cb = b.min(open_ground[open_ground.len() - 1][0]);
            pier_ground.push(clip_polyline_x(open_ground, ca, cb));
        }
        let clipped_stem = poly_merge_envelope(&stem, &out_lid, false, false);
        if clipped_stem.len() >= 2 {
            out_ground = poly_merge_envelope(&out_ground, &clipped_stem, true, true);
        }
    }

    // Pass 2: Widening caps -> Lid (clipped upward against ground).
    for (center, pts) in &raw_piers {
        let cap_idx = cap_index(pts);
        if cap_idx == 0 {
            continue;
        }
        has_cap = true;
        let start = cap_idx - 2;
        let slice = &pts[start..];
        let mut cap = Vec::with_capacity(2 * slice.len());
        for &[w, z] in slice.iter().rev() {
            cap.push([center - w * 0.5, z]);
        }
        for &[w, z] in slice.iter() {
            cap.push([center + w * 0.5, z]);
        }
        let clipped_cap = poly_merge_envelope(&cap, &out_ground, true, false);
        if clipped_cap.len() >= 2 {
            out_lid = poly_merge_envelope(&out_lid, &clipped_cap, false, true);
        }
    }

    for point in out_ground.iter_mut().chain(&mut out_lid) {
        *point = point.map(text8);
    }
    clean_polyline(&mut out_ground);
    clean_polyline(&mut out_lid);

    let pier_top_intervals = closed_clearance_intervals(&out_ground, &out_lid, 0.01);

    Ok(CompiledPiers {
        ground_with_piers: out_ground,
        lid_with_piers: out_lid,
        has_cap,
        pier_top_intervals,
        pier_ground,
    })
}

/// Enforce monotonic station order and drop consecutive near-duplicate vertices (`|dx| < 0.01 && |dz| < 0.01`).
fn clean_polyline(pts: &mut Vec<[f32; 2]>) {
    if pts.len() < 2 {
        return;
    }
    for i in 1..pts.len() {
        if pts[i][0] < pts[i - 1][0] {
            pts[i][0] = pts[i - 1][0];
        }
    }
    let mut out = Vec::with_capacity(pts.len());
    out.push(pts[0]);
    for &p in &pts[1..] {
        let prev = *out.last().unwrap();
        if (p[0] - prev[0]).abs() < 0.01 && (p[1] - prev[1]).abs() < 0.01 {
            continue;
        }
        out.push(p);
    }
    *pts = out;
}

/// Intervals `[a, b]` inside the opening where `|lid(x) - ground(x)| <= tol`.
fn closed_clearance_intervals(ground: &[[f32; 2]], lid: &[[f32; 2]], tol: f32) -> Vec<(f32, f32)> {
    let mut xs: Vec<f32> = ground.iter().chain(lid.iter()).map(|p| p[0]).collect();
    xs.sort_by(f32::total_cmp);
    xs.dedup();
    let eval_mid = |poly: &[[f32; 2]], xm: f32| -> f32 {
        let i = poly
            .partition_point(|p| p[0] <= xm)
            .clamp(1, poly.len() - 1);
        super::table::ip(poly[i - 1][0], poly[i - 1][1], poly[i][0], poly[i][1], xm)
    };
    let mut intervals: Vec<(f32, f32)> = Vec::new();
    for w in xs.windows(2) {
        if w[0] < w[1] {
            let xm = 0.5 * (w[0] + w[1]);
            if (eval_mid(lid, xm) - eval_mid(ground, xm)).abs() <= tol {
                if let Some(last) = intervals.last_mut()
                    && last.1 == w[0]
                {
                    last.1 = w[1];
                } else {
                    intervals.push((w[0], w[1]));
                }
            }
        }
    }
    intervals
}

/// Find the contiguous part of a horizontal bridge lid over the channel.
fn ground_clipped_opening(
    ground: &[[f32; 2]],
    a: [f32; 2],
    b: [f32; 2],
) -> Result<([f32; 2], [f32; 2])> {
    let flat = a[1] == b[1];
    let lid = |x| super::table::ip(a[0], a[1], b[0], b[1], x);
    let clearance = |p: [f32; 2]| lid(p[0]) - p[1];
    let left = a[0].max(ground.first().context("empty bridge approach")?[0]);
    let right = b[0].min(ground.last().context("empty bridge approach")?[0]);
    ensure!(
        left < right,
        "bridge lid does not overlap the ground profile"
    );
    let left_ground = inward_ground(ground, left, true)?;
    let right_ground = inward_ground(ground, right, false)?;
    let mut profile = vec![[left, left_ground]];
    profile.extend(ground.iter().filter(|p| left < p[0] && p[0] < right));
    profile.push([right, right_ground]);
    let start = profile
        .iter()
        .position(|&p| clearance(p) > 0.0)
        .context("no opening below the bridge lid")?;
    let end = start
        + profile[start..]
            .iter()
            .rposition(|&p| clearance(p) > 0.0)
            .unwrap_or(0);
    ensure!(
        profile[start..=end].iter().all(|&p| clearance(p) > 0.0),
        "bridge lid has more than one ground-clipped opening"
    );
    let intersection = |p: [f32; 2], q: [f32; 2]| {
        use super::table::ip;
        if flat {
            [text8(ip(p[1], p[0], q[1], q[0], a[1])), a[1]]
        } else {
            let x = text8(ip(clearance(p), p[0], clearance(q), q[0], 0.0));
            [x, text8(lid(x))]
        }
    };
    let left = if start == 0 {
        [left, rounded_edge_ground(ground, left, left_ground)]
    } else {
        intersection(profile[start - 1], profile[start])
    };
    let right = if end + 1 == profile.len() {
        [right, rounded_edge_ground(ground, right, right_ground)]
    } else {
        intersection(profile[end], profile[end + 1])
    };
    Ok((left, right))
}
/// A bridge face section, the same opening without piers, and its soffit.
pub(super) struct Face {
    pub(super) section: Section,
    pub(super) tall: Section,
    /// Positive-clearance spans before pier installation.
    clear_spans: Vec<(f32, f32)>,
    pub(super) openings: Vec<(f32, f32)>,
    pub(super) open: Section,
    pub(super) soffit: f32,
    roof_polyline: Option<Vec<[f32; 2]>>,
    open_roof_polyline: Option<Vec<[f32; 2]>>,
    has_pier_caps: bool,
    debris: Vec<FloatingDebris>,
    pub(super) pier_top_intervals: Vec<(f32, f32)>,
    pub(super) lid_min: f32,
    pub(super) face_ground_max: f32,
    /// Ground under each pier, from its left to its right edge.
    pub(super) pier_ground: Vec<Vec<[f32; 2]>>,
}

/// Ground at a computed station of a face record (an opening end).
/// Computed elevations are text-rounded to 8-character fields.
fn rounded_edge_ground(profile: &[[f32; 2]], station: f32, ground: f32) -> f32 {
    if profile.iter().any(|p| p[0] == station) {
        ground
    } else {
        text8(ground)
    }
}

fn inward_ground(profile: &[[f32; 2]], station: f32, left_edge: bool) -> Result<f32> {
    if left_edge {
        let end = profile.partition_point(|p| p[0] <= station);
        if end > 0 && profile[end - 1][0] == station {
            return Ok(profile[end - 1][1]);
        }
    }
    ground_at(profile, station)
}

/// The `.x01` round trip of one value: the most decimals that fit in 8
/// characters, trailing zeros stripped, parsed back as float32.
pub fn text8(value: f32) -> f32 {
    if !value.is_finite() {
        return value;
    }
    let x = f64::from(value);
    let integer = format!("{:.0}", x.abs().trunc()).len() + usize::from(x < 0.0);
    let decimals = 8usize.saturating_sub(integer + 1);
    let text = format!("{x:.decimals$}");
    // A rounding carry can add a digit (9999.9996 -> "10000.000").
    let text = if text.len() > 8 && decimals > 0 {
        format!("{x:.prec$}", prec = decimals - 1)
    } else {
        text
    };
    text.parse::<f32>().unwrap_or(value)
}

fn ground_at(profile: &[[f32; 2]], station: f32) -> Result<f32> {
    use crate::hydraulic::Point;
    let i = profile.partition_point(|p| p[0] < station);
    let next = *profile
        .get(i)
        .context("bridge station outside ground profile")?;
    if next[0] == station {
        return Ok(next[1]);
    }
    let previous = profile
        .get(i.wrapping_sub(1))
        .context("bridge station before ground profile")?;
    Ok(Point::from(*previous)
        .at_station(Point::from(next), station)
        .elevation)
}

fn is_flat_horizontal_lid(open_lid: &[[f32; 2]]) -> bool {
    open_lid
        .windows(2)
        .all(|w| w[0][0] == w[1][0] || w[0][1] == w[1][1])
}

#[cfg(test)]
mod tests {
    use super::{
        clip_opening_to_ground_and_lid, compile_piers_from_raw, ground_clipped_opening,
        poly_merge_envelope, symmetric_flat_deck,
    };

    #[test]
    fn explicit_face_uses_authored_points_roughness_and_independent_banks() -> anyhow::Result<()> {
        use ras_commander_fast_preprocess_hdf::AttrValue;
        let approach = super::super::tests::rectangular_section();
        let attributes = super::Record::from([
            ("BR US Left Bank".into(), AttrValue::F32(1.0)),
            ("BR US Right Bank".into(), AttrValue::F32(f32::MAX)),
        ]);
        let info = super::Record::from([
            ("US BR Profile (Index)".into(), AttrValue::I64(0)),
            ("US BR Profile (Count)".into(), AttrValue::I64(2)),
            ("US BR Mann (Index)".into(), AttrValue::I64(0)),
            ("US BR Mann (Count)".into(), AttrValue::I64(1)),
        ]);
        let bed = [[0.0, 1.0], [10.0, 2.0]];
        let manning = [[0.0, 0.042]];
        let input = super::bridge_face_input(&approach, &attributes, &info, &bed, &manning, "US")?;
        assert_eq!(input.points, bed);
        assert_eq!(input.manning, manning);
        assert_eq!(input.banks, [1.0, approach.banks[1]]);
        assert_ne!(approach.points, bed);
        Ok(())
    }

    #[test]
    fn blocked_obstruction_is_clipped_to_the_opening_before_being_stamped() -> anyhow::Result<()> {
        let mut section = super::super::tests::rectangular_section();
        section.points = vec![[2.0, 1.0], [8.0, 1.0]];
        section.obstructions = vec![
            crate::ObstructionBlock {
                left: 0.0,
                right: 4.0,
                elevation: 4.0,
            },
            crate::ObstructionBlock {
                left: 9.0,
                right: 10.0,
                elevation: 6.0,
            },
        ];
        super::stamp_opening_obstructions(&mut section)?;
        assert_eq!(
            section.points,
            [[2.0, 4.0], [4.0, 4.0], [4.0, 1.0], [8.0, 1.0]]
        );
        assert!(section.obstructions.is_empty());
        Ok(())
    }

    #[test]
    fn bridge_face_crest_retains_exposed_overbank() {
        let ground = [[0.0, 5.0], [10.0, 5.0]];
        let deck = [[0.0, 9.0], [4.0, 9.0]];
        let roadway = super::super::pressure::Roadway::build(
            &ground,
            &[[0.0, 0.04]],
            &deck,
            [0.0, 10.0],
            2.6,
        );
        let crest = super::bridge_face_crest(&ground, &deck, &roadway.spans, true);
        assert_eq!(crest.len(), 2);
        assert_eq!((crest[0].right, crest[0].crest_right), (4.0, 9.0));
        assert_eq!((crest[1].left, crest[1].crest_left), (4.0, 5.0));
        assert_eq!((crest[1].right, crest[1].crest_right), (10.0, 5.0));
        assert_eq!(
            super::bridge_face_crest(&ground, &[], &roadway.spans, true),
            roadway.spans
        );
    }

    #[test]
    fn production_deck_requires_matching_flat_faces() {
        let lid = [
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 3.0],
            [5.0, 3.0],
            [5.0, 0.0],
            [6.0, 0.0],
        ];
        let road = [[0.0, 4.0], [6.0, 4.0]];
        assert!(symmetric_flat_deck(&lid, &lid, &road, &road));
        let mut slope = lid;
        slope[3][1] += 0.1;
        assert!(!symmetric_flat_deck(&slope, &slope, &road, &road));
        assert!(!symmetric_flat_deck(&lid, &slope, &road, &road));
        assert!(!symmetric_flat_deck(
            &lid,
            &lid,
            &road,
            &[[0.0, 4.0], [6.0, 4.2]]
        ));
    }

    #[test]
    fn horizontal_soffit_clips_to_ground_intersections() {
        let ground = [[10.0, 9.0], [12.0, 3.0], [18.0, 3.0], [20.0, 9.0]];
        assert_eq!(
            ground_clipped_opening(&ground, [8.0, 6.0], [21.0, 6.0]).unwrap(),
            ([11.0, 6.0], [19.0, 6.0])
        );
    }

    #[test]
    fn horizontal_soffit_honors_authored_end_with_submerged_ground() {
        let ground = [[10.0, 9.0], [12.0, 3.0], [18.0, 3.0], [20.0, 9.0]];
        assert_eq!(
            ground_clipped_opening(&ground, [14.0, 6.0], [21.0, 6.0]).unwrap(),
            ([14.0, 3.0], [19.0, 6.0])
        );
    }

    #[test]
    fn horizontal_soffit_rounds_the_ground_at_an_authored_end() {
        let ground = [[0.0, 73.613716], [1.0, 73.613716], [2.0, 73.613716]];
        assert_eq!(
            ground_clipped_opening(&ground, [0.5, 80.0], [1.5, 80.0]).unwrap(),
            ([0.5, 73.61372], [1.5, 73.61372])
        );
    }

    #[test]
    fn horizontal_soffit_refuses_two_disjoint_openings() {
        let ground = [
            [10.0, 9.0],
            [12.0, 3.0],
            [15.0, 6.0],
            [18.0, 3.0],
            [20.0, 9.0],
        ];
        assert!(ground_clipped_opening(&ground, [10.0, 6.0], [20.0, 6.0]).is_err());
    }

    #[test]
    fn production_flat_deck_refuses_interior_ground_ridge_on_either_face() {
        let lid = [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 4.0],
            [9.0, 4.0],
            [9.0, 0.0],
            [10.0, 0.0],
        ];
        let road = [[0.0, 5.0], [10.0, 5.0]];
        assert!(symmetric_flat_deck(&lid, &lid, &road, &road));
        let continuous = [[0.0, 0.0], [5.0, 3.0], [10.0, 0.0]];
        let split = [[0.0, 0.0], [5.0, 5.0], [10.0, 0.0]];
        assert!(super::validate_flat_deck_ground(&lid, &continuous, &continuous).is_ok());
        for (downstream, upstream) in [(&split, &continuous), (&continuous, &split)] {
            let error = super::validate_flat_deck_ground(&lid, downstream, upstream).unwrap_err();
            assert!(format!("{error:#}").contains("more than one ground-clipped opening"));
        }
    }

    #[test]
    fn clipped_lid_uses_channel_sides_of_vertical_ground_edges() {
        let ground = [
            [0.0, 8.0],
            [2.0, 8.0],
            [2.0, 1.0],
            [8.0, 2.0],
            [8.0, 9.0],
            [10.0, 9.0],
        ];
        assert_eq!(
            ground_clipped_opening(&ground, [2.0, 5.0], [8.0, 5.0]).unwrap(),
            ([2.0, 1.0], [8.0, 2.0])
        );
    }

    #[test]
    fn validate_flat_deck_profiles_refuses_sloped_soffit() {
        let flat = [
            [0.0, 600.0],
            [100.0, 600.0],
            [100.0, 648.1],
            [400.0, 648.1],
            [400.0, 600.0],
            [500.0, 600.0],
        ];
        let sloped = [
            [0.0, 600.0],
            [100.0, 600.0],
            [100.0, 650.21],
            [400.0, 648.1],
            [400.0, 600.0],
            [500.0, 600.0],
        ];
        let road = [[0.0, 655.0], [500.0, 655.0]];
        assert!(super::validate_flat_deck_profiles(&flat, &flat, &road, &road, 670.0).is_ok());
        let err =
            super::validate_flat_deck_profiles(&sloped, &sloped, &road, &road, 670.0).unwrap_err();
        assert!(
            err.to_string().contains("sloped soffit"),
            "unexpected error: {err:#}"
        );
    }

    #[test]
    fn bridge_compiled_crest_preserves_ground_and_deck_changes_without_bank_knots() {
        let ground = [[0.0, 12.0], [4.0, 2.0], [6.0, 2.0], [10.0, 12.0]];
        let deck = [[0.0, 7.0], [10.0, 7.0]];
        let crest = super::visible_crest(&ground, &deck);
        assert_eq!(
            crest
                .iter()
                .map(|span| [span.left, span.crest_left, span.right, span.crest_right])
                .collect::<Vec<_>>(),
            [
                [0.0, 12.0, 2.0, 7.0],
                [2.0, 7.0, 8.0, 7.0],
                [8.0, 7.0, 10.0, 12.0]
            ],
        );
    }

    #[test]
    fn bridge_abutment_end_vertices_follow_the_visible_profile() {
        let ground = [[0.0, 10.0], [10.0, 10.0]];
        assert_eq!(
            super::merge_abutment(&ground, &[[2.0, 9.0], [5.0, 12.0], [8.0, 9.0]]),
            [
                [0.0, 10.0],
                [3.0, 10.0],
                [5.0, 12.0],
                [7.0, 10.0],
                [10.0, 10.0]
            ],
        );
        assert_eq!(
            super::merge_abutment(&ground, &[[2.0, 10.0], [5.0, 12.0], [8.0, 10.0]]),
            [
                [0.0, 10.0],
                [2.0, 10.0],
                [5.0, 12.0],
                [8.0, 10.0],
                [10.0, 10.0]
            ],
        );
        let ground_with_knot = [[0.0, 10.0], [2.0, 10.0], [10.0, 10.0]];
        assert_eq!(
            super::merge_abutment(&ground_with_knot, &[[2.0, 9.0], [8.0, 9.0]]),
            ground_with_knot,
        );
        assert_eq!(
            super::merge_abutment(&ground, &[[2.0, 9.0], [2.0, 12.0], [8.0, 12.0], [8.0, 9.0]]),
            [
                [0.0, 10.0],
                [2.0, 10.0],
                [2.0, 12.0],
                [8.0, 12.0],
                [8.0, 10.0],
                [10.0, 10.0]
            ],
        );
    }

    #[test]
    fn poly_merge_upper_envelope_inserts_vertical_abutment_toe_step() {
        let ground = [[3550.0, 610.0], [3601.0, 610.5477], [3650.0, 611.0]];
        let abutment = [[3601.0, 611.5], [3650.0, 650.0]];
        let merged = poly_merge_envelope(&ground, &abutment, true, true);
        assert!(merged.contains(&[3601.0, 610.5477]));
        assert!(merged.contains(&[3601.0, 611.5]));
        assert_eq!(merged.last(), Some(&[3650.0, 650.0]));
    }

    #[test]
    fn clip_opening_handles_compound_lid_and_unset_sentinels() {
        let ground = [[0.0, 600.0], [100.0, 540.0], [500.0, 540.0], [600.0, 600.0]];
        let raw_lid = [
            [0.0, 3.402_823_5e38],
            [100.0, 540.0],
            [100.1, 560.0],
            [300.0, 565.0],
            [499.9, 560.0],
            [500.0, 540.0],
            [600.0, 3.402_823_5e38],
        ];
        let super::ClippedOpening {
            ground: og,
            lid: ol,
            ..
        } = clip_opening_to_ground_and_lid(&ground, &raw_lid).unwrap();
        assert_eq!(og.first().unwrap()[0], 100.0);
        assert_eq!(og.last().unwrap()[0], 500.0);
        let low_chord = ol.iter().map(|p| p[1]).fold(f32::NEG_INFINITY, f32::max);
        assert_eq!(low_chord, 565.0);
    }

    #[test]
    fn clipped_face_retains_disjoint_passages_and_the_dry_ridge() {
        let ground = [[0.0, 0.0], [4.0, 0.0], [5.0, 10.0], [6.0, 0.0], [10.0, 0.0]];
        let roof = [[0.0, 5.0], [10.0, 5.0]];
        let opening = clip_opening_to_ground_and_lid(&ground, &roof).unwrap();
        assert_eq!(opening.spans, [(0.0, 4.5), (5.5, 10.0)]);
        assert!(opening.ground.contains(&[4.5, 5.0]));
        assert!(opening.ground.contains(&[5.0, 10.0]));
        assert!(opening.ground.contains(&[5.5, 5.0]));
        assert_eq!(super::gaps_between_spans(&opening.spans), [(4.5, 5.5)]);
    }

    #[test]
    fn widening_cap_activates_below_the_low_chord_and_closes_the_stem_top() {
        let ground = [[0.0, 0.0], [10.0, 0.0]];
        let lid = [[0.0, 10.0], [10.0, 10.0]];
        let pier = (5.0, vec![[2.0, 0.0], [2.0, 8.0], [4.0, 10.0]]);
        let compiled = compile_piers_from_raw(&ground, &lid, vec![pier]).unwrap();
        assert!(compiled.has_cap);
        assert_eq!(compiled.pier_top_intervals, [(4.0, 6.0)]);
        assert_eq!(
            compiled
                .lid_with_piers
                .iter()
                .map(|point| point[1])
                .reduce(f32::min),
            Some(8.0)
        );
    }

    #[test]
    fn two_pass_piers_compile_stepped_narrowing_and_equal_elev_widening_caps() {
        let open_ground = [[0.0, 600.0], [100.0, 600.0]];
        let open_lid = [[0.0, 650.0], [100.0, 650.0]];
        // Narrowing stepped pier: 8@600 -> 8@620 -> 6@620 -> 6@653 at center 50.
        let stepped = compile_piers_from_raw(
            &open_ground,
            &open_lid,
            vec![(
                50.0,
                vec![[8.0, 600.0], [8.0, 620.0], [6.0, 620.0], [6.0, 653.0]],
            )],
        )
        .unwrap();
        assert!(!stepped.has_cap);
        assert_eq!(stepped.pier_top_intervals, vec![(47.0, 53.0)]);
        assert!(stepped.ground_with_piers.contains(&[46.0, 620.0]));
        assert!(stepped.ground_with_piers.contains(&[47.0, 650.0]));

        // Equal-elevation step-widening pier below flat lid: 3.12@35.11 -> 4.95@35.11 under 36.75.
        let flat_g = [[0.0, 20.0], [100.0, 20.0]];
        let flat_l = [[0.0, 36.75], [100.0, 36.75]];
        let cap = compile_piers_from_raw(
            &flat_g,
            &flat_l,
            vec![(50.0, vec![[3.12, 35.11], [4.95, 35.11]])],
        )
        .unwrap();
        assert!(cap.has_cap);
        let lid_min = cap
            .lid_with_piers
            .iter()
            .map(|p| p[1])
            .fold(f32::INFINITY, f32::min);
        assert!((lid_min - 35.11).abs() < 1e-4, "got {lid_min}");
    }

    #[test]
    fn edge_sloping_four_point_lid_is_not_classified_flat() {
        let sloped = [
            [10.0, 610.0],
            [10.0, 650.21],
            [110.0, 648.1],
            [110.0, 610.0],
        ];
        assert!(!super::is_flat_horizontal_lid(&sloped));
        let flat = [[10.0, 610.0], [10.0, 650.0], [110.0, 650.0], [110.0, 610.0]];
        assert!(super::is_flat_horizontal_lid(&flat));
    }

    #[test]
    fn poly_merge_envelope_drops_covered_ground_knots() {
        let ground = [
            [0.0, 500.0],
            [20.0, 498.0],
            [50.0, 495.0],
            [80.0, 498.0],
            [100.0, 500.0],
        ];
        let pier = [[10.0, 520.0], [90.0, 520.0]];
        let merged = poly_merge_envelope(&ground, &pier, true, true);
        assert!(
            !merged
                .iter()
                .any(|p| p[0] == 20.0 || p[0] == 50.0 || p[0] == 80.0),
            "covered ground knots should be omitted: {merged:?}"
        );
    }
}
