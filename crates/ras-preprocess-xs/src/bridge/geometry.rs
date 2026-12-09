use anyhow::{Context, Result, bail, ensure};
use hdf5_reader::Hdf5File;
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use super::{
    EnergyBridge, Friction, ReachLoss,
    table::{FaceAbove, TableSpec},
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
#[derive(Clone)]
pub struct BridgeGeometry {
    pub id: String,
    pub methods: Methods,
    sections: [Section; 4],
    direct_opening_sections: bool,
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
    /// Lowest lid-profile elevation of each face.
    pub lid_min: [f32; 2],
    /// Lowest authored deck elevation of each face.
    pub deck_low: [f32; 2],
    /// Bridge field A: the 12th `BR Coef=` field (HDF `Low Cord Weir Check`)
    /// when authored, else the upstream low chord
    /// Only the default is exercised; an authored value that differs
    /// from the low chord is refused, because the readers of field A are not
    /// all mapped.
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
    /// Use the opening-local approaches and exact low-flow section properties.
    pub(crate) fn with_direct_opening_approaches(
        mut self,
        [upstream, downstream]: [Section; 2],
    ) -> Result<Self> {
        for (index, section) in [(0, downstream), (3, upstream)] {
            let [left, right] = section.banks;
            self.bank_ground[index] = [
                ground_at(&section.points, left)?,
                ground_at(&section.points, right)?,
            ];
            self.top_ground[index] = section
                .points
                .iter()
                .map(|point| point[1])
                .fold(f32::NEG_INFINITY, f32::max);
            self.sections[index] = section;
        }
        self.direct_opening_sections = true;
        Ok(self)
    }

    pub(crate) fn uses_direct_opening_sections(&self) -> bool {
        self.direct_opening_sections
    }

    /// Use another friction-slope averaging for every step.
    pub fn set_friction(&mut self, friction: Friction) {
        for loss in &mut self.losses {
            loss.friction = friction;
        }
    }

    pub fn energy_solver(&self, cache: bool) -> Result<EnergyBridge<'_>> {
        ensure!(
            !self.has_pier_caps()
                || (self.tables.enabled
                    && self.methods.momentum_cd.is_none()
                    && self.methods.yarnell_k.is_none()
                    && !self.methods.wspro),
            "widening pier caps require the tabulated standard-step method"
        );
        let mut bridge =
            EnergyBridge::new(self.sections.each_ref(), self.ceilings, self.losses, cache)?;
        bridge.direct_opening_sections = self.direct_opening_sections;
        bridge.reuse_upstream_face_critical = self.is_sloped_deck_standard_step();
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
            // the native lid reference field C: z - A / T at the full-opening
            // elevation.
            let invert = self.sections[face].invert();
            let z = self.lid_min[face - 1].max(invert + 0.01 + 0.01);
            let (a, t) = bridge.exact_area_width(face, z);
            if a > 0.0 && t > 0.0 {
                bridge.lid[face] = Some((self.lid_min[face - 1], z - a / t, invert));
            }
        }
        bridge.use_face_exact([&self.faces_above[0], &self.faces_above[1]])?;
        if self.tables.enabled {
            bridge.use_tables(&self.table_specs())?;
            bridge.use_pier_tables(
                [&self.open_faces[0], &self.open_faces[1]],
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
    let file = hdf.file();
    let attrs = records(&file.dataset(&format!("{STRUCTURES}/Attributes"))?)?;
    let infos = records(&file.dataset(&format!("{STRUCTURES}/Table Info"))?)?;
    let coefs = records(&file.dataset(&format!("{STRUCTURES}/Bridge Coefficient Attributes"))?)?;
    ensure!(
        attrs.len() == infos.len(),
        "structure attributes and table info row counts differ"
    );
    let mut bridge_idx = 0usize;
    for (row, info) in attrs.iter().zip(&infos) {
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
            .get(bridge_idx)
            .with_context(|| format!("missing bridge coefficients for {id}"))?;
        bridge_idx += 1;
        if id == name {
            return validate_flat_bridge_records(hdf, row, info, coef);
        }
    }
    anyhow::bail!("bridge {name} not found")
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
            coefficient.is_finite() && coefficient > 0.0,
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
    let sections = read_geometry(hdf)?.sections;
    let [ds_index, us_index] = approach_indices(row, &sections)?;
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
                let coefficients = structure_bridge_coefficients(&coefficient_rows, index);
                ensure!(
                    coefficients.len() == 1,
                    "expected one bridge coefficient record"
                );
                let c = coefficients[0];
                let [ds, us] = approach_indices(row, &geometry.sections)?;
                let [downstream, upstream] =
                    [geometry.sections[ds].clone(), geometry.sections[us].clone()];
                let local_piers = piers.iter().filter(|pier| {
                    integer(pier, "Structure ID").is_ok_and(|id| id as usize == index)
                });
                let ds_face = interior(
                    &downstream,
                    info,
                    &profiles,
                    local_piers.clone(),
                    &pier_data,
                    "DS",
                )?;
                let us_face = interior(&upstream, info, &profiles, local_piers, &pier_data, "US")?;
                let upstream_lid = profile(&profiles, info, "US BR Lid Profile")?;
                let roadway =
                    |face: &str| profile(&profiles, info, &format!("{face} BR Weir Profile"));
                build_bridge(BridgeInputs {
                    structure: row,
                    coefficients: c,
                    approaches: [downstream, upstream],
                    faces: [ds_face, us_face],
                    transitions: [
                        approach_transition(&section_attributes[ds])?,
                        approach_transition(&section_attributes[us])?,
                    ],
                    roadway: [roadway("DS")?, roadway("US")?],
                    upstream_lid: Some(upstream_lid),
                    friction,
                })
            })();
            Ok((id, result))
        })
        .collect()
}

pub(crate) struct BridgeInputs<'a> {
    pub structure: &'a Record,
    pub coefficients: &'a Record,
    pub approaches: [Section; 2],
    pub faces: [Face; 2],
    pub transitions: [[f32; 2]; 2],
    pub roadway: [&'a [[f32; 2]]; 2],
    pub upstream_lid: Option<&'a [[f32; 2]]>,
    pub friction: Friction,
}

pub(crate) fn structure_bridge_coefficients(rows: &[Record], index: usize) -> Vec<&Record> {
    rows.iter()
        .filter(|c| integer(c, "Structure ID").is_ok_and(|id| id as usize == index))
        .collect()
}

pub(crate) fn approach_transition(section: &Record) -> Result<[f32; 2]> {
    Ok([floats(section, "Contr")?, floats(section, "Expan")?])
}

pub(crate) fn build_bridge(inputs: BridgeInputs<'_>) -> Result<BridgeGeometry> {
    let BridgeInputs {
        structure: row,
        coefficients: c,
        approaches: [downstream, upstream],
        faces: [ds_face, us_face],
        transitions: [downstream_transition, upstream_transition],
        roadway: [ds_road, us_road],
        upstream_lid,
        friction,
    } = inputs;
    ensure!(floats(row, "Weir Skew")? == 0.0, "skewed bridge deck");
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
    ensure!(!methods.wspro, "WSPRO method is not implemented");
    let (ds_soffit, us_soffit) = (ds_face.soffit, us_face.soffit);
    let lid_min = [ds_face.lid_min, us_face.lid_min];
    let pier_ground = [ds_face.pier_ground.clone(), us_face.pier_ground.clone()];
    let upstream_distance = floats(row, "Upstream Distance")?;
    let deck_width = floats(row, "Weir Width")?;
    let available = |length| length - upstream_distance - deck_width;
    let downstream_lengths = if upstream_lid.is_some() {
        [available(upstream.lengths[1]); 3]
    } else {
        upstream.lengths.map(available)
    };
    let outer_loss = |lengths, [contraction, expansion]: [f32; 2]| ReachLoss {
        lengths,
        contraction,
        expansion,
        friction,
    };
    // Zero bridge coefficients are unset in the authored record. The
    // interior step then uses the upstream approach coefficients;
    // Bridge Hydraulics agrees only with that reading (B1 status).
    let authored = [floats(row, "BR Contraction")?, floats(row, "BR Expansion")?];
    let interior = if authored == [0.0, 0.0] {
        upstream_transition
    } else {
        authored
    };
    let losses = [
        outer_loss(downstream_lengths, downstream_transition),
        ReachLoss {
            lengths: [deck_width; 3],
            contraction: interior[0],
            expansion: interior[1],
            friction,
        },
        outer_loss([upstream_distance; 3], upstream_transition),
    ];
    // Restrict the diagnostic to stages beneath the open-channel deck.
    let ceilings = [ds_soffit, ds_soffit, us_soffit, us_soffit].map(f32::next_down);
    let high = |profile: &[[f32; 2]]| {
        profile
            .iter()
            .map(|p| p[1])
            .fold(f32::NEG_INFINITY, f32::max)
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
    let bank_ground = [
        banks(&downstream, downstream.banks)?,
        banks(&downstream, ds_face.section.banks)?,
        banks(&upstream, us_face.section.banks)?,
        banks(&upstream, upstream.banks)?,
    ];
    let top_ground = [
        ground_top(&downstream),
        ground_top(&downstream),
        ground_top(&upstream),
        ground_top(&upstream),
    ];
    let weir_c = floats(row, "Weir Coef")?;
    ensure!(
        text(row, "Weir Shape")? == "Broad Crested",
        "ogee roadway is not implemented"
    );
    let mut high_flow = HighFlow {
        cd_pressure: floats(c, "Submerged Inlet-Outlet Cd")?,
        cd_sluice: floats(c, "Submerged Inlet Cd")?,
        max_submergence: floats(row, "Weir Max Submergence")?,
        roadways: [
            super::pressure::Roadway::build(
                &upstream.points,
                &upstream.manning,
                us_road,
                us_face.section.banks,
                weir_c,
            ),
            super::pressure::Roadway::build(
                &downstream.points,
                &downstream.manning,
                ds_road,
                ds_face.section.banks,
                weir_c,
            ),
        ],
        max_flow: floats(row, "HTAB Max Flow")?,
        eg_criteria: if integer(row, "Use EG for Pressure Criteria")? != 0 {
            1.0
        } else {
            0.0
        },
    };
    if upstream_lid.is_some() {
        attach_roadway_section(&mut high_flow.roadways[0], &upstream, us_face.section.banks);
        attach_roadway_section(
            &mut high_flow.roadways[1],
            &downstream,
            ds_face.section.banks,
        );
    }
    let authored_upstream_roadway = upstream_lid
        .filter(|_| !high_flow.max_flow.is_finite() || high_flow.max_flow <= 0.0)
        .and_then(|lid| high_flow.roadways[0].for_range(&upstream.points, us_road, lid));
    let (ds_high, us_high) = (high(ds_road), high(us_road));
    // field F of each face: the lowest deck elevation above the
    // ground.
    let deck_low = [
        super::pressure::Roadway::deck_low(&downstream.points, ds_road),
        super::pressure::Roadway::deck_low(&upstream.points, us_road),
    ];
    let faces_above = [
        ds_face.above(
            ds_high,
            high_flow.roadways[1].spans.clone(),
            upstream_lid.map(|_| downstream.banks),
        ),
        us_face.above(
            us_high,
            high_flow.roadways[0].spans.clone(),
            upstream_lid.map(|_| upstream.banks),
        ),
    ];
    let authored_check = floats(c, "Low Cord Weir Check")?;
    ensure!(
        !authored_check.is_finite() || authored_check == us_soffit,
        "Low Cord Weir Check {authored_check} differs from the low chord {us_soffit}:                      the readers of bridge +0xd0 are not mapped"
    );
    Ok(BridgeGeometry {
        low_chord_check: if authored_check.is_finite() {
            authored_check
        } else {
            us_soffit
        },
        deck_low,
        lid_min,
        faces_above,
        high_flow,
        authored_upstream_roadway,
        hw_max: floats(row, "HTAB HW Max")?,
        chords: [(ds_soffit, high(ds_road)), (us_soffit, high(us_road))],
        bank_ground,
        top_ground,
        tables: TableOptions::default(),
        id: text(row, "Groupname")?.to_owned(),
        methods,
        direct_opening_sections: false,
        sections: [downstream, ds_face.section, us_face.section, upstream],
        open_faces: [ds_face.open, us_face.open],
        ceilings,
        losses,
        pier_ground,
    })
}

fn attach_roadway_section(
    roadway: &mut super::pressure::Roadway,
    approach: &Section,
    banks: [f32; 2],
) {
    if approach.ineffective.is_empty() {
        return;
    }
    let mut points = Vec::new();
    for span in &roadway.spans {
        if points.last() != Some(&[span.left, span.crest_left]) {
            points.push([span.left, span.crest_left]);
        }
        points.push([span.right, span.crest_right]);
    }
    roadway.section = Some(super::pressure::WeirSection::new(
        points,
        &approach.manning,
        banks,
        &approach.ineffective,
        1.0,
    ));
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

pub(crate) fn pier_face_profile<'a>(
    data: &'a [[f32; 2]],
    row: &Record,
    face: &str,
) -> Result<(f32, &'a [[f32; 2]])> {
    let station = floats(row, &format!("{face} Station"))?;
    let points = profile(data, row, &format!("{face} Profile"))?;
    ensure!(
        station.is_finite()
            && points.iter().all(|[width, elevation]| {
                width.is_finite() && *width >= 0.0 && elevation.is_finite()
            })
            && points.iter().any(|[width, _]| *width > 0.0)
            && points
                .first()
                .zip(points.last())
                .is_some_and(|(base, top)| base[1] < top[1])
            && points.windows(2).all(|pair| pair[0][1] <= pair[1][1]),
        "invalid {face} pier width-elevation profile"
    );
    Ok((station, points))
}

fn interior<'a>(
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
    build_face(
        approach,
        left_edge,
        right_edge,
        roof,
        ground_clipped,
        false,
        piers,
        pier_data,
        face,
    )
}

pub(crate) fn rectangular_window(lid: &[[f32; 2]; 4]) -> bool {
    lid[0][0] == lid[1][0]
        && lid[1][0] < lid[2][0]
        && lid[2][0] == lid[3][0]
        && lid[1][1] == lid[2][1]
        && lid[0][1] < lid[1][1]
        && lid[3][1] < lid[2][1]
}

/// Match the openings encoded by a lid with vertical walls or by flat lid
/// panels separated by gaps. A gap has an undefined lid elevation.
pub(crate) fn multiple_opening_windows(
    ground: &[[f32; 2]],
    lid: &[[f32; 2]],
    expected: usize,
) -> Result<Vec<[[f32; 2]; 4]>> {
    let rectangular: Vec<_> = lid
        .windows(4)
        .filter_map(|segment| <&[[f32; 2]; 4]>::try_from(segment).ok())
        .filter(|segment| rectangular_window(segment))
        .copied()
        .collect();
    if rectangular.len() == expected {
        return Ok(rectangular);
    }

    ensure!(
        lid.iter().all(|point| point[0].is_finite())
            && lid.windows(2).all(|segment| segment[0][0] <= segment[1][0]),
        "bridge lid stations are not ordered"
    );
    let panels: Vec<_> = lid
        .split(|point| point[1].is_nan())
        .filter(|panel| !panel.is_empty())
        .collect();
    ensure!(
        panels.len() == expected,
        "expected {expected} bridge openings, found {} flat lid panels",
        panels.len()
    );
    panels
        .into_iter()
        .map(|panel| {
            let [left, right] = panel else {
                bail!("flat lid panel must have two endpoints");
            };
            ensure!(
                left[0] < right[0] && left[1].is_finite() && left[1] == right[1],
                "bridge lid panel must be level and have positive width"
            );
            Ok([
                [left[0], ground_at(ground, left[0])?],
                *left,
                *right,
                [right[0], ground_at(ground, right[0])?],
            ])
        })
        .collect()
}

pub(crate) fn rectangular_face<'a>(
    approach: &Section,
    lid: &[[f32; 2]; 4],
    piers: impl Iterator<Item = &'a Record>,
    pier_data: &[[f32; 2]],
    face: &str,
) -> Result<Face> {
    build_face(
        approach,
        lid[0],
        lid[3],
        [lid[1], lid[2]],
        false,
        true,
        piers,
        pier_data,
        face,
    )
}

#[allow(clippy::too_many_arguments)]
fn build_face<'a>(
    approach: &Section,
    left_edge: [f32; 2],
    right_edge: [f32; 2],
    roof: [[f32; 2]; 2],
    ground_clipped: bool,
    preserve_overbank: bool,
    piers: impl Iterator<Item = &'a Record>,
    pier_data: &[[f32; 2]],
    face: &str,
) -> Result<Face> {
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

    let build = |openings: &[(f32, f32)], label: &str, wall_top: f32| -> Result<Section> {
        let mut result = approach.clone();
        result.id = format!("{} {face} bridge face{label}", approach.id);
        // The relief opening can lie entirely in an overbank. Keep both
        // stations outside that face so its wetted area stays in that zone.
        if !preserve_overbank || (approach.banks[1] > left && approach.banks[0] < right) {
            result.banks = approach.banks.map(|bank| bank.clamp(left, right));
        }
        result.points.clear();
        // The opening ends are not walls in the record: the face is the
        // clipped ground, and its terminal walls stand only once the water
        // is above both ends (Junction 9.55 face tables, rows 24 to 33;
        // `beaver-slope-1` free flow 29 of 29 bitwise with this). Interior
        // pier edges are walls to the soffit.
        result.walls_above_both_ends = true;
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
    Ok(Face {
        section: build(&openings, "", soffit)?,
        open: build(&[(left, right)], " without piers", soffit)?,
        // Above the low chord the pier columns stay dry.
        tall: build(&openings, " pier columns", 1.0e6)?,
        openings,
        soffit,
        sloped_soffit: sloped.then_some(roof),
        cap_roof,
        pier_ground,
        // field G: the lid's walls stand on the ground at the opening ends,
        // so the lid acts from the higher end (213.5 on both Beaver faces,
        //).
        lid_min: left_edge[1]
            .max(inward_ground(&approach.points, left, ground_clipped)?)
            .max(right_edge[1].max(ground_at(&approach.points, right)?))
            .min(soffit),
    })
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
pub(crate) struct Face {
    pub(crate) section: Section,
    pub(super) tall: Section,
    pub(super) openings: Vec<(f32, f32)>,
    pub(crate) open: Section,
    pub(crate) soffit: f32,
    sloped_soffit: Option<[[f32; 2]; 2]>,
    cap_roof: Vec<[f32; 2]>,
    pub(super) lid_min: f32,
    /// Ground under each pier, from its left to its right edge.
    pub(super) pier_ground: Vec<Vec<[f32; 2]>>,
}

impl Face {
    fn above(
        &self,
        high: f32,
        crest: Vec<super::pressure::Span>,
        banks: Option<[f32; 2]>,
    ) -> FaceAbove {
        FaceAbove::with_banks(
            self.tall.clone(),
            self.openings.clone(),
            self.soffit,
            high,
            crest,
            banks.unwrap_or(self.tall.banks),
        )
        .with_sloped_soffit(&self.section, self.sloped_soffit)
        .with_pier_caps(&self.section, self.cap_roof.clone())
    }
}

/// Ground at a computed station of a face record (a pier edge or an
/// opening end). RasProcess writes the face profiles into the `.x01` run
/// file as 8-character text, and the preprocessor parses them back
/// so a computed elevation is text-rounded.
fn edge_ground(profile: &[[f32; 2]], station: f32) -> Result<f32> {
    Ok(rounded_edge_ground(
        profile,
        station,
        ground_at(profile, station)?,
    ))
}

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

#[cfg(test)]
mod tests {
    use super::{ground_clipped_opening, symmetric_flat_deck};

    #[test]
    fn qualified_flat_faces_keep_the_two_endpoint_right_wall_gate() -> super::Result<()> {
        use super::super::{pressure::Span, table::PropertyTable};
        use super::*;
        use crate::{ElevationGrid, PreparedSection};
        use ras_commander_fast_preprocess_hdf::AttrValue;

        let flat = [
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 4.0],
            [8.0, 4.0],
            [8.0, 0.0],
            [10.0, 0.0],
        ];
        let mut sloped = flat;
        sloped[3][1] = 5.0;
        let road = [[0.0, 6.0], [10.0, 6.0]];
        validate_flat_deck_profiles(&flat, &flat, &road, &road, 7.0)?;
        for (ds, us) in [(&sloped, &flat), (&flat, &sloped)] {
            let error = validate_flat_deck_profiles(ds, us, &road, &road, 7.0).unwrap_err();
            assert!(error.to_string().contains("sloped soffit"));
        }

        let approach = Section {
            id: "approach".into(),
            reach: ["River".into(), "Reach".into()],
            rs: "1".into(),
            points: vec![[0.0, 3.0], [2.0, 3.0], [5.0, 0.0], [10.0, 0.0]],
            banks: [2.0, 8.0],
            manning: vec![[0.0, 0.035]],
            flow_slices: [1; 3],
            levees: [None; 2],
            grid: ElevationGrid {
                start: 0.0,
                increment: 1.0,
                count: 10,
            },
            lengths: [10.0; 3],
            ineffective: Vec::new(),
            obstructions: Vec::new(),
            unsupported: Vec::new(),
            manning_irregular: None,
            pilot: None,
            inline_auxiliary: false,
            lid: None,
            walls_above_both_ends: false,
        };
        validate_flat_deck_ground(&flat, &approach.points, &approach.points)?;
        let info = Record::from([
            ("DS BR Profile (Count)".into(), AttrValue::I64(0)),
            ("DS XS Profile (Count)".into(), AttrValue::I64(0)),
            ("DS BR Lid Profile (Index)".into(), AttrValue::I64(0)),
            ("DS BR Lid Profile (Count)".into(), AttrValue::I64(6)),
        ]);
        let stage = 2.0; // The right end is wet, the left is dry, and the soffit is clear.
        for (lid, diagnostic) in [(&flat, false), (&sloped, true)] {
            let face = interior(&approach, &info, lid, std::iter::empty(), &[], "DS")?;
            let above = face.above(
                6.0,
                vec![Span {
                    left: 0.0,
                    right: 10.0,
                    crest_left: 6.0,
                    crest_right: 6.0,
                }],
                Some(approach.banks),
            );
            assert_eq!(above.is_single_sloped_opening(), diagnostic);
            let spec = TableSpec {
                top: 8.0,
                chords: Some((face.soffit, 6.0)),
                banks: vec![stage],
                top_ground: None,
                face: Some(above),
            };
            let prepared = PreparedSection::new(&face.section)?;
            let gated = prepared.at_unpacked(stage)[8];
            let ungated = prepared.with_independent_right_wall().at_unpacked(stage)[8];
            assert!(0.0 < ungated && ungated < gated);
            let table = PropertyTable::build(&face.section, 0.01, &spec)?;
            let (_, conveyance, _) = table.lookup(stage).expect("inserted stage");
            assert_eq!(conveyance[1], if diagnostic { ungated } else { gated });
        }
        Ok(())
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
}
