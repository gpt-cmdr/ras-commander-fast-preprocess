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
        let mut bridge =
            EnergyBridge::new(self.sections.each_ref(), self.ceilings, self.losses, cache)?;
        bridge.direct_opening_sections = self.direct_opening_sections;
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
            let face = (slot == 1 || slot == 2).then(|| self.chords[slot - 1]);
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
                let mut indices = [0; 2];
                for (slot, face) in ["DS", "US"].into_iter().enumerate() {
                    let section_id = format!(
                        "{}, {} ({})",
                        text(row, &format!("{face} River"))?,
                        text(row, &format!("{face} Reach"))?,
                        text(row, &format!("{face} RS"))?,
                    );
                    indices[slot] = geometry
                        .sections
                        .iter()
                        .position(|section| section.id == section_id)
                        .with_context(|| format!("missing approach {section_id}"))?;
                }
                let [ds, us] = indices;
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
    let downstream_lengths = upstream
        .lengths
        .map(|length| length - upstream_distance - deck_width);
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
    let high_flow = HighFlow {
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
    let (ds_high, us_high) = (high(ds_road), high(us_road));
    // field F of each face: the lowest deck elevation above the
    // ground.
    let deck_low = [
        super::pressure::Roadway::deck_low(&downstream.points, ds_road),
        super::pressure::Roadway::deck_low(&upstream.points, us_road),
    ];
    let faces_above = [
        FaceAbove::new(
            ds_face.tall.clone(),
            ds_face.openings.clone(),
            ds_soffit,
            ds_high,
            high_flow.roadways[1].spans.clone(),
        ),
        FaceAbove::new(
            us_face.tall.clone(),
            us_face.openings.clone(),
            us_soffit,
            us_high,
            high_flow.roadways[0].spans.clone(),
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
    let window = lid
        .get(1..5)
        .and_then(|points| <&[[f32; 2]; 4]>::try_from(points).ok())
        .filter(|points| lid.len() == 6 && rectangular_window(points))
        .context("bridge face does not have a single rectangular deck opening")?;
    rectangular_face(approach, window, piers, pier_data, face)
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
    let left = lid[1][0];
    let right = lid[2][0];
    let soffit = lid[1][1];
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

    let mut openings = Vec::new();
    let mut pile_limits = Vec::new();
    for pier in piers {
        ensure!(integer(pier, "Use Debris")? == 0, "pier debris");
        let (center, points) = pier_face_profile(pier_data, pier, face)?;
        ensure!(
            points.len() == 2
                && points[0][0] == points[1][0]
                && points[0][0] > 0.0
                && points[1][1] >= soffit,
            "pier does not extend to the soffit at a constant width"
        );
        let half = points[0][0] / 2.0;
        pile_limits.push((center - half, center + half, points[0][1]));
    }
    pile_limits.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut start = left;
    let mut pier_ground = Vec::new();
    for &(a, b, _) in &pile_limits {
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
    for (a, b, base) in pile_limits {
        ensure!(
            a > start && b < right,
            "overlapping or out-of-opening piers"
        );
        let bed = ground_at(&approach.points, a)?.min(ground_at(&approach.points, b)?);
        let lowest = approach
            .points
            .iter()
            .filter(|p| a < p[0] && p[0] < b)
            .map(|p| p[1])
            .fold(bed, f32::min);
        ensure!(base <= lowest, "pier is suspended above ground");
        openings.push((start, a));
        start = b;
    }
    openings.push((start, right));

    let build = |openings: &[(f32, f32)], label: &str, wall_top: f32| -> Result<Section> {
        let mut result = approach.clone();
        result.id = format!("{} {face} bridge face{label}", approach.id);
        // The relief opening can lie entirely in an overbank. Keep both
        // stations outside that face so its wetted area stays in that zone.
        if approach.banks[1] > left && approach.banks[0] < right {
            result.banks = approach.banks.map(|bank| bank.clamp(left, right));
        }
        result.points.clear();
        // The opening ends are not walls in the record: the face is the
        // clipped ground, and its terminal walls stand only once the water
        // is above both ends (Junction 9.55 face tables, rows 24 to 33;
        // `beaver-slope-1` free flow 29 of 29 bitwise with this). Interior
        // pier edges are walls to the soffit.
        result.walls_above_both_ends = true;
        for (k, &(a, b)) in openings.iter().enumerate() {
            if k > 0 {
                result.points.push([a, wall_top]);
            }
            result.points.push([a, edge_ground(&approach.points, a)?]);
            let first = approach.points.partition_point(|p| p[0] <= a);
            let last = approach.points.partition_point(|p| p[0] < b);
            result
                .points
                .extend_from_slice(&approach.points[first..last]);
            result.points.push([b, edge_ground(&approach.points, b)?]);
            if k + 1 < openings.len() {
                result.points.push([b, wall_top]);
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
        pier_ground,
        // field G: the lid's walls stand on the ground at the opening ends,
        // so the lid acts from the higher end (213.5 on both Beaver faces,
        //).
        lid_min: lid[0][1]
            .max(ground_at(&approach.points, left)?)
            .max(lid[3][1].max(ground_at(&approach.points, right)?))
            .min(soffit),
    })
}

/// A bridge face section, the same opening without piers, and its soffit.
pub(crate) struct Face {
    pub(crate) section: Section,
    pub(super) tall: Section,
    pub(super) openings: Vec<(f32, f32)>,
    pub(crate) open: Section,
    pub(crate) soffit: f32,
    pub(super) lid_min: f32,
    /// Ground under each pier, from its left to its right edge.
    pub(super) pier_ground: Vec<Vec<[f32; 2]>>,
}

/// Ground at a computed station of a face record (a pier edge or an
/// opening end). RasProcess writes the face profiles into the `.x01` run
/// file as 8-character text, and the preprocessor parses them back
/// so a computed elevation is text-rounded.
fn edge_ground(profile: &[[f32; 2]], station: f32) -> Result<f32> {
    let g = ground_at(profile, station)?;
    if profile.iter().any(|p| p[0] == station) {
        return Ok(g);
    }
    Ok(text8(g))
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
