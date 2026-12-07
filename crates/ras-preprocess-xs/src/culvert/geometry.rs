use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::GeometryHdf;

use super::{Barrel, BarrelRun, Correction, Group, Shape, coefficients};
use crate::bridge::{HtabRequest, htab_requests};
use crate::geometry::{Record, floats, integer, records, text};

const STRUCTURES: &str = "Geometry/Structures";

pub struct Culvert {
    pub name: String,
    pub request: HtabRequest,
    pub downstream_section: String,
    pub upstream_section: String,
    pub groups: Vec<Group>,
    pub corrections: Vec<Correction>,
    /// Lowest point of the upstream roadway (weir) profile, if authored.
    /// Above it plus 0.01 native runs the culvert/roadway iteration.
    pub roadway_minimum: Option<f32>,
    /// Upstream roadway weir (broad crested), on the upstream approach
    /// ground with the structure weir coefficient.
    pub roadway: Option<crate::bridge::pressure::Roadway>,
    /// Weir maximum submergence.
    pub max_submergence: f32,
    /// Summary words of the upstream and downstream internal sections
    /// when both roadway profiles and sections are available.
    pub internal: Option<[super::internal::InternalWords; 2]>,
    /// The two internal-section profiles, as Ras.exe wrote them to the run
    /// file.
    pub internal_profiles: Option<[Vec<[f32; 2]>; 2]>,
    /// Weir-record word 9: the plan's `UNET WFX`, Job Control field 2 of the
    /// run file.
    pub weir_exponent: Option<f32>,
}

impl Culvert {
    /// Context word field A, the roadway weir minimum z_w
    /// the larger internal-section road minimum.
    pub fn weir_minimum(&self) -> Option<f32> {
        match self.internal {
            Some([us, ds]) => Some(us.road_minimum.max(ds.road_minimum)),
            None => self.roadway_minimum.map(|z| z + 0.01),
        }
    }

    /// Range word 0x0e, the lower range target: the upstream
    /// internal section's road minimum.
    pub fn lower_target(&self) -> Option<f32> {
        match self.internal {
            Some([us, _]) => Some(us.road_minimum),
            None => self.roadway_minimum.map(|z| z + 0.01),
        }
    }
}

/// Decode authored groups. Each candidate can be refused independently.
pub fn read_culverts(
    hdf: &GeometryHdf,
    corrections: &[Correction],
) -> Result<Vec<(String, Result<Culvert>)>> {
    let geometry = crate::read_geometry(hdf).ok();
    read_culverts_with(hdf, corrections, geometry.as_ref())
}

/// Decode authored groups with the roadway built on the given geometry and
/// the run file `.x##` beside the HDF (when exactly one is there).
pub fn read_culverts_with(
    hdf: &GeometryHdf,
    corrections: &[Correction],
    geometry: Option<&crate::Geometry>,
) -> Result<Vec<(String, Result<Culvert>)>> {
    let run = super::runfile::sibling(hdf.path())
        .and_then(|path| path.map(|p| super::runfile::RunFile::read(&p)).transpose())
        .map_err(|e| format!("{e:#}"));
    read_culverts_run(
        hdf,
        corrections,
        geometry,
        run.as_ref().map(Option::as_ref).map_err(String::clone),
    )
}

/// Decode authored groups with the roadway built on the given geometry and
/// run file. The preprocessor's plain-text input is the run file Ras.exe
/// writes for the plan: the culvert internal sections and the
/// weir exponent come from it, never from the `.g##` text. Culverts are
/// refused when a geometry is given and the run file is not.
pub fn read_culverts_run(
    hdf: &GeometryHdf,
    corrections: &[Correction],
    geometry: Option<&crate::Geometry>,
    run: std::result::Result<Option<&super::runfile::RunFile>, String>,
) -> Result<Vec<(String, Result<Culvert>)>> {
    ensure!(
        hdf.root_attributes()?.is_us_customary() == Some(true),
        "experimental culverts require US customary units"
    );
    let file = hdf.file();
    let attributes = records(&file.dataset(&format!("{STRUCTURES}/Attributes"))?)?;
    let requests = htab_requests(hdf)?;
    let group_rows = records(&file.dataset(&format!("{STRUCTURES}/Culvert Groups/Attributes"))?)?;
    let table_info = records(&file.dataset(&format!("{STRUCTURES}/Table Info"))?)?;
    ensure!(
        table_info.len() == attributes.len(),
        "structure table info length mismatch"
    );
    let mut by_structure = vec![Vec::new(); attributes.len()];
    for group in &group_rows {
        let index = usize::try_from(integer(group, "Structure ID")?)?;
        by_structure
            .get_mut(index)
            .context("invalid culvert group structure ID")?
            .push(group);
    }

    let mut output = Vec::new();
    for ((structure, request), group_rows) in attributes.iter().zip(requests).zip(by_structure) {
        if request.kind != "Culvert" {
            continue;
        }
        let name = request.name.clone();
        let result = (|| {
            let count = usize::try_from(integer(structure, "Culvert Groups")?)?;
            ensure!(
                count > 0 && count == group_rows.len(),
                "culvert group count mismatch"
            );
            let mut applied = Vec::new();
            let mut groups = Vec::new();
            for row in group_rows {
                let (group, correction) = read_group(row, corrections).with_context(|| {
                    format!("culvert group {}", text(row, "Name").unwrap_or_default())
                })?;
                for correction in correction.into_iter().chain(
                    [
                        Correction::FullFlowGravity,
                        Correction::RoadwayBracketUpdate,
                    ]
                    .into_iter()
                    .chain((count > 1).then_some(Correction::GroupSplitBarrelCount))
                    .filter(|c| corrections.contains(c)),
                ) {
                    if !applied.contains(&correction) {
                        applied.push(correction);
                    }
                }
                groups.push(group);
            }
            let key = (
                text(structure, "River")?.trim().to_string(),
                text(structure, "Reach")?.trim().to_string(),
                text(structure, "RS")?.trim().to_string(),
            );
            // The internal sections Ras.exe built: their
            // points, Manning stations, banks and ineffective areas.
            let internal_sections = match (geometry, &run) {
                (None, _) => None,
                (Some(_), Ok(Some(run))) => Some((
                    run.culverts.get(&key).with_context(|| {
                        format!(
                            "culvert {key:?} is absent from the run file {}",
                            run.path.display()
                        )
                    })?,
                    run.checked_weir_exponent()?,
                )),
                (Some(_), Ok(None)) => anyhow::bail!(
                    "no run file (.x##) beside the geometry: the culvert internal sections and the weir                      exponent come from the plan's run file"
                ),
                (Some(_), Err(e)) => anyhow::bail!("run file: {e}"),
            };
            if let (Some(geometry), Some(_)) = (geometry, &internal_sections) {
                let find = |id: String| {
                    geometry
                        .sections
                        .iter()
                        .find(|s| s.id == id)
                        .with_context(|| format!("missing approach {id}"))
                };
                let us = find(section_id(structure, "US")?)?;
                let ds = find(section_id(structure, "DS")?)?;
                ensure!(
                    us.levees.iter().chain(&ds.levees).all(Option::is_none),
                    "culvert internal section with levees"
                );
            }
            let internal = internal_sections.map(|(sections, _)| {
                sections.internal.clone().map(|s| {
                    (
                        super::internal::internal_words(&s.points, &s.ineffective, s.banks),
                        s,
                    )
                })
            });
            let weir_exponent = internal_sections.map(|(_, p)| p);
            // The weir core receives the upstream internal section
            // with its own Manning stations, banks and blocks.
            let roadway = match (&internal, weir_exponent) {
                (Some([(_, up), _]), Some(power)) => {
                    let section = crate::bridge::pressure::WeirSection::new(
                        up.points.clone(),
                        &up.manning,
                        up.banks,
                        &up.ineffective,
                        power,
                    );
                    Some(crate::bridge::pressure::Roadway::from_section(
                        section,
                        up.banks,
                        floats(structure, "Weir Coef")?,
                    ))
                }
                _ => None,
            };
            let (internal, internal_profiles) = match internal {
                Some([(uw, up), (dw, dp)]) => (Some([uw, dw]), Some([up.points, dp.points])),
                None => (None, None),
            };
            Ok(Culvert {
                name: name.clone(),
                downstream_section: section_id(structure, "DS")?,
                upstream_section: section_id(structure, "US")?,
                request,
                groups,
                corrections: applied,
                // field B of the upstream internal section; the
                // lower range target is this + 0.01.
                roadway_minimum: internal.map(|[us, _]| us.raised_minimum),
                roadway,
                max_submergence: floats(structure, "Weir Max Submergence")?,
                internal,
                internal_profiles,
                weir_exponent,
            })
        })();
        output.push((name, result));
    }
    Ok(output)
}

fn section_id(structure: &Record, end: &str) -> Result<String> {
    ensure!(
        text(structure, &format!("{end} Type"))? == "XS",
        "{end} end lacks a cross section"
    );
    Ok(format!(
        "{}, {} ({})",
        text(structure, &format!("{end} River"))?,
        text(structure, &format!("{end} Reach"))?,
        text(structure, &format!("{end} RS"))?,
    ))
}

pub(super) fn read_group(
    row: &Record,
    requested: &[Correction],
) -> Result<(Group, Option<Correction>)> {
    let chart = u16::try_from(integer(row, "Chart")?)?;
    let shape = match integer(row, "Shape")? {
        1 => Shape::Circular,
        2 => Shape::Box,
        3 if chart == 36 => Shape::PipeArch31,
        3 => Shape::PipeArch,
        4 => Shape::Ellipse,
        5 => Shape::Arch,
        6 => Shape::Semicircle,
        7 => Shape::LowArch,
        8 => Shape::HighArch,
        id => anyhow::bail!(
            "unsupported culvert shape {id} ({})",
            text(row, "Shape Name")?
        ),
    };
    let roughness = floats(row, "Mann Top")?;
    ensure!(integer(row, "Use Momentum")? == 0, "momentum option");
    let scale = u8::try_from(integer(row, "Scale")?)?;
    let (coefficients, applied) = coefficients(chart, scale, requested)?;
    let run = BarrelRun {
        barrel: Barrel::new(shape, floats(row, "Rise")?, floats(row, "Span")?)?
            .with_fill(floats(row, "Depth Blocked")?)?,
        inlet_invert: floats(row, "US Invert")?,
        outlet_invert: floats(row, "DS Invert")?,
        length: floats(row, "Length")?,
        roughness,
        bottom_roughness: {
            let depth = floats(row, "Depth for Bottom Mann")?;
            let n = floats(row, "Mann Bottom")?;
            (n != roughness && n > 0.0).then_some((depth, n))
        },
        entrance_loss: floats(row, "Entrance Loss")?,
        exit_loss: floats(row, "Exit Loss")?,
        tolerance: 0.01,
        full_friction: if requested.contains(&Correction::FullFlowGravity) {
            super::outlet::corrected_full_friction()
        } else {
            super::outlet::FULL_FRICTION
        },
    };
    let barrels = u32::try_from(integer(row, "Barrels")?)?;
    ensure!(barrels > 0, "culvert group has no barrels");
    Ok((
        Group {
            run,
            barrels,
            coefficients,
            forced_control: None,
        },
        applied,
    ))
}
