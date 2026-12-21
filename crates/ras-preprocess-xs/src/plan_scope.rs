//! Plan inputs that can change the authored 1D geometry before preprocessing.

use std::{fs, path::Path};

use anyhow::{Context, Result};
use ras_commander_fast_preprocess_hdf::{GeometryHdf, landcover::read_fixed_strings};

use crate::friction::FrictionMode;
use crate::geometry::{XS, records, text};

const UNGAGED: &str = "Ungaged Area Lateral Inflow needs native 1D preprocessing";
const SA_BREACH: &str =
    "Simplified Physical Breach at a storage-area connection needs native 1D preprocessing";
const UNSTEADY_ENCROACHMENT: &str = "Unsteady Encroachments need native 1D preprocessing";

#[derive(Default)]
struct PlanFeatures {
    geometry: Option<String>,
    geometry_count: usize,
    unsteady_flow: bool,
    encroachment_targets: Vec<[String; 3]>,
    encroachment_errors: Vec<&'static str>,
    ungaged: bool,
    unsteady_encroachment: bool,
    unsteady_encroach_method1_only: bool,
    unsteady_encroach_stations: Vec<UnsteadyEncroachStation>,
    sa_breaches: Vec<String>,
    gages: Vec<[String; 3]>,
    invalid_gage: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct UnsteadyEncroachStation {
    pub river: String,
    pub reach: String,
    pub station: String,
    pub left: f32,
    pub right: f32,
}

fn parse_plan(text: &str) -> PlanFeatures {
    let mut features = PlanFeatures {
        unsteady_encroach_method1_only: true,
        ..Default::default()
    };
    let mut enc_river = String::new();
    let mut enc_reach = String::new();
    let mut enabled_connection = None;
    let mut physical_method = false;
    let mut disregard_breaches = false;
    for (key, value) in text.lines().filter_map(|line| line.split_once('=')) {
        let key = key.trim().trim_start_matches('\u{feff}');
        let value = value.trim();
        if key.eq_ignore_ascii_case("Geom File") {
            features.geometry_count += 1;
            features.geometry = Some(value.to_ascii_lowercase());
        } else if key.eq_ignore_ascii_case("Flow File") {
            features.unsteady_flow |= numbered_extension(value, b'u');
        } else if key.eq_ignore_ascii_case("Ungaged Area Lateral Inflow") {
            features.ungaged |= !value.is_empty();
        } else if key.eq_ignore_ascii_case("Unsteady Encroach River")
            || key.eq_ignore_ascii_case("Encroach River")
        {
            enc_river = value.to_owned();
        } else if key.eq_ignore_ascii_case("Unsteady Encroach Reach")
            || key.eq_ignore_ascii_case("Encroach Reach")
        {
            enc_reach = value.to_owned();
        } else if key.eq_ignore_ascii_case("Unsteady Encroach Base Plan File") {
            features.unsteady_encroachment |= !value.is_empty();
        } else if key.eq_ignore_ascii_case("Unsteady Encroach RS") && !value.is_empty() {
            features.unsteady_encroachment = true;
            match encroachment_card(value) {
                Ok((station, limits)) => {
                    features.encroachment_targets.push([
                        enc_river.clone(),
                        enc_reach.clone(),
                        station.to_owned(),
                    ]);
                    if let Some([left, right]) = limits {
                        features
                            .unsteady_encroach_stations
                            .push(UnsteadyEncroachStation {
                                river: enc_river.clone(),
                                reach: enc_reach.clone(),
                                station: station.to_owned(),
                                left,
                                right,
                            });
                    } else {
                        features.unsteady_encroach_method1_only = false;
                    }
                }
                Err(reason) => {
                    add_reason(&mut features.encroachment_errors, reason);
                    features.unsteady_encroach_method1_only = false;
                }
            }
        } else if key.eq_ignore_ascii_case("Ungaged Area Gage Location") {
            let fields: Vec<_> = value.split(',').map(str::trim).collect();
            match fields.as_slice() {
                [_, river, reach, station]
                    if !river.is_empty() && !reach.is_empty() && !station.is_empty() =>
                {
                    features.gages.push([
                        river.to_string(),
                        reach.to_string(),
                        station.to_string(),
                    ]);
                }
                _ => features.invalid_gage = true,
            }
        } else if key.eq_ignore_ascii_case("Breach Loc") {
            let fields: Vec<_> = value.split(',').map(str::trim).collect();
            enabled_connection = match fields.as_slice() {
                ["", "", "", enabled, name, ..]
                    if enabled.eq_ignore_ascii_case("true") && !name.is_empty() =>
                {
                    Some(*name)
                }
                _ => None,
            };
            physical_method = false;
        } else if key.eq_ignore_ascii_case("Breach Method") {
            physical_method = value == "1";
        } else if key.eq_ignore_ascii_case("Simplified Physical Breach Downcutting") {
            if let Some(connection) = enabled_connection.filter(|_| physical_method) {
                features.sa_breaches.push(connection.to_owned());
            }
        } else if key.eq_ignore_ascii_case("Disregard all Breaches") {
            disregard_breaches = matches!(value, "-1" | "1") || value.eq_ignore_ascii_case("true");
        }
    }
    if disregard_breaches {
        features.sa_breaches.clear();
    }
    features.gages.sort();
    features
}

fn add_reason(reasons: &mut Vec<&'static str>, reason: &'static str) {
    if !reasons.contains(&reason) {
        reasons.push(reason);
    }
}

fn encroachment_card(value: &str) -> Result<(&str, Option<[f32; 2]>), &'static str> {
    const MALFORMED: &str = "malformed or incomplete unsteady encroachment section card";
    const LIMITS: &str = "invalid fixed unsteady encroachment limits";
    let mut fields = value.split(',').map(str::trim);
    let station = fields.next().ok_or(MALFORMED)?.trim_end_matches('*').trim();
    let left = fields.next().ok_or(MALFORMED)?;
    let right = fields.next().ok_or(MALFORMED)?;
    let method = fields.next().ok_or(MALFORMED)?;
    if station.is_empty() || method.parse::<u32>().is_err() {
        return Err(MALFORMED);
    }
    if method != "1" {
        return Ok((station, None));
    }
    if left.is_empty() || right.is_empty() {
        return Err(LIMITS);
    }
    let left = left.parse::<f32>().map_err(|_| MALFORMED)?;
    let right = right.parse::<f32>().map_err(|_| MALFORMED)?;
    if !left.is_finite() || !right.is_finite() || left >= right {
        return Err(LIMITS);
    }
    Ok((station, Some([left, right])))
}

fn unresolved_encroachment_target(
    [river, reach, station]: &[String; 3],
    sections: &[[&str; 3]],
) -> Option<&'static str> {
    let rivers = || sections.iter().filter(|row| row[0] == river);
    let reaches = || rivers().filter(|row| row[1] == reach);
    if rivers().next().is_none() {
        return Some("unsteady encroachment river could not be resolved");
    }
    if reaches().next().is_none() {
        return Some("unsteady encroachment reach could not be resolved");
    }
    if !reaches().any(|row| {
        let saved = row[2].trim_end_matches('*').trim();
        saved == station
            || saved
                .parse::<f64>()
                .ok()
                .zip(station.parse::<f64>().ok())
                .is_some_and(|(a, b)| a.is_finite() && a == b)
    }) {
        return Some("unsteady encroachment section station could not be resolved");
    }
    None
}

fn numbered_extension(extension: &str, prefix: u8) -> bool {
    matches!(extension.as_bytes(), [p, a, b]
        if p.eq_ignore_ascii_case(&prefix) && a.is_ascii_digit() && b.is_ascii_digit())
}

fn read_plan(path: &Path) -> Result<PlanFeatures> {
    let data = fs::read(path).with_context(|| format!("reading {}", path.display()))?;
    Ok(parse_plan(&String::from_utf8_lossy(&data)))
}

fn associated_plans(path: &Path) -> Result<Vec<PlanFeatures>> {
    let stem = path
        .file_stem()
        .and_then(|name| name.to_str())
        .unwrap_or_default();
    let stem = stem.strip_suffix(".tmp").unwrap_or(stem);
    let Some((project, extension)) = stem.rsplit_once('.') else {
        return Ok(Vec::new());
    };
    if numbered_extension(extension, b'p') {
        let plan = path.with_file_name(stem);
        return if plan.is_file() {
            Ok(vec![read_plan(&plan)?])
        } else {
            Ok(Vec::new())
        };
    }
    if !numbered_extension(extension, b'g') {
        return Ok(Vec::new());
    }
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut plans = Vec::new();
    for entry in fs::read_dir(parent)? {
        let entry = entry?;
        let name = entry.file_name();
        if name
            .to_str()
            .and_then(|name| name.rsplit_once('.'))
            .is_some_and(|(base, ext)| {
                base.eq_ignore_ascii_case(project) && numbered_extension(ext, b'p')
            })
            && entry.path().is_file()
        {
            let features = read_plan(&entry.path())?;
            if features
                .geometry
                .as_deref()
                .is_some_and(|g| g.eq_ignore_ascii_case(extension))
            {
                plans.push(features);
            }
        }
    }
    Ok(plans)
}

fn common_ungaged_gages<'a>(
    plans: &'a [PlanFeatures],
    sections: &[crate::Section],
) -> Option<&'a [[String; 3]]> {
    let resolve = |plan: &PlanFeatures| {
        if !plan.ungaged || plan.invalid_gage || plan.gages.is_empty() {
            return None;
        }
        let mut indices = plan
            .gages
            .iter()
            .map(|gage| {
                crate::topology::ungaged_gage_section(sections, gage).map(|(index, _)| index)
            })
            .collect::<Result<Vec<_>>>()
            .ok()?;
        indices.sort_unstable();
        Some(indices)
    };
    let (first, others) = plans.split_first()?;
    let indices = resolve(first)?;
    others
        .iter()
        .all(|plan| resolve(plan).as_ref() == Some(&indices))
        .then_some(first.gages.as_slice())
}

fn supported_ungaged_gages<'a>(
    hdf: &GeometryHdf,
    plans: &'a [PlanFeatures],
) -> Result<&'a [[String; 3]]> {
    anyhow::ensure!(
        hdf.root_attributes()?.is_us_customary() == Some(true),
        "ungaged inflow support uses US customary reach lengths"
    );
    let mut geometry = crate::read_geometry(hdf)?;
    let gages = common_ungaged_gages(plans, &geometry.sections)
        .context("plans do not agree on the ungaged area gage cross sections")?;
    let mut topology = crate::read_topology_input(hdf, None)?;
    crate::apply_ungaged_inflows(&mut geometry, &mut topology, gages)?;
    Ok(gages)
}

/// Plan-dependent geometry inputs and any features that must be preprocessed natively.
#[derive(Default)]
pub struct PlanGeometry {
    pub ungaged_gages: Vec<[String; 3]>,
    pub unsteady_encroach_stations: Vec<UnsteadyEncroachStation>,
    pub refusals: Vec<&'static str>,
}

fn selected_plan_features(hdf_path: &Path, plan_path: &Path) -> Result<PlanFeatures> {
    let stem = hdf_path
        .file_stem()
        .and_then(|name| name.to_str())
        .unwrap_or_default();
    let stem = stem.strip_suffix(".tmp").unwrap_or(stem);
    let Some((project, extension)) = stem.rsplit_once('.') else {
        anyhow::bail!(
            "--plan requires a .g##.hdf or .p##.hdf input: {}",
            hdf_path.display()
        );
    };
    let parent = hdf_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
        .canonicalize()
        .with_context(|| format!("resolving parent directory of {}", hdf_path.display()))?;
    let plan_canon = plan_path
        .canonicalize()
        .with_context(|| format!("resolving selected plan {}", plan_path.display()))?;
    anyhow::ensure!(
        plan_canon.is_file(),
        "selected plan {} is not a file",
        plan_path.display()
    );
    let plan_name = plan_canon
        .file_name()
        .and_then(|name| name.to_str())
        .and_then(|name| name.rsplit_once('.'));
    if numbered_extension(extension, b'p') {
        anyhow::ensure!(
            plan_canon.parent() == Some(parent.as_path())
                && plan_name.is_some_and(|(base, ext)| {
                    base.eq_ignore_ascii_case(project) && ext.eq_ignore_ascii_case(extension)
                }),
            "selected plan {} must match {}",
            plan_path.display(),
            stem
        );
        return read_plan(&plan_canon);
    }
    if numbered_extension(extension, b'g') {
        anyhow::ensure!(
            plan_canon.parent() == Some(parent.as_path())
                && plan_name.is_some_and(|(base, ext)| {
                    base.eq_ignore_ascii_case(project) && numbered_extension(ext, b'p')
                }),
            "selected plan {} must be a sibling .p## plan for {}",
            plan_path.display(),
            project
        );
        let features = read_plan(&plan_canon)?;
        anyhow::ensure!(
            features.geometry_count == 1
                && features
                    .geometry
                    .as_deref()
                    .is_some_and(|g| g.eq_ignore_ascii_case(extension)),
            "selected plan {} must reference geometry {}",
            plan_path.display(),
            extension
        );
        return Ok(features);
    }
    anyhow::bail!(
        "--plan requires a .g##.hdf or .p##.hdf input: {}",
        hdf_path.display()
    );
}

/// Resolve plan features once before compiling 1D tables. A geometry HDF can be
/// shared by several plans, which must agree on the ungaged-area gages unless
/// an explicit plan file is supplied via [`plan_geometry_for_plan`].
pub fn plan_geometry(hdf: &GeometryHdf) -> Result<PlanGeometry> {
    plan_geometry_for_plan(hdf, None)
}

/// Resolve plan features for either one explicitly selected `.p##` plan or,
/// when `selected_plan` is `None`, all sibling `.p##` plans that reference the
/// geometry HDF.
pub fn plan_geometry_for_plan(
    hdf: &GeometryHdf,
    selected_plan: Option<&Path>,
) -> Result<PlanGeometry> {
    let selected = selected_plan
        .map(|plan_path| selected_plan_features(hdf.path(), plan_path))
        .transpose()?;
    let file = hdf.file();
    let Ok(attributes) = file.dataset(&format!("{XS}/Attributes")) else {
        return Ok(PlanGeometry::default());
    };
    if attributes.shape().first().is_none_or(|&count| count == 0) {
        return Ok(PlanGeometry::default());
    }
    let plans = match selected {
        Some(plan) => vec![plan],
        None => associated_plans(hdf.path())?,
    };
    let has_selected_plan = selected_plan.is_some();
    let ungaged = plans.iter().any(|plan| plan.ungaged)
        || read_fixed_strings(file, "Geometry/GeomPreprocess/IBC_CON/CIBCTYP")?
            .is_some_and(|codes| codes.iter().any(|code| code.trim() == "UF"));
    let mut geometry = PlanGeometry::default();
    if ungaged {
        match supported_ungaged_gages(hdf, &plans) {
            Ok(gages) => geometry.ungaged_gages = gages.to_vec(),
            Err(_) => geometry.refusals.push(UNGAGED),
        }
    }
    // Keep fail-closed refusal when --plan is omitted and any associated plan enables
    // unsteady encroachment, while populating parsed Method 1 stations when a single plan
    // is explicitly selected.
    let hdf_has_encroachment = file
        .dataset("Geometry/Cross Sections/Encroachment_L_R")
        .is_ok();
    let active_encroachment =
        hdf_has_encroachment || plans.iter().any(|plan| plan.unsteady_encroachment);
    if active_encroachment {
        if has_selected_plan
            && plans.len() == 1
            && plans[0].unsteady_encroach_method1_only
            && !plans[0].unsteady_encroach_stations.is_empty()
        {
            geometry.unsteady_encroach_stations = plans[0].unsteady_encroach_stations.clone();
        }
        // Keep refusal active for all methods until Method 1 XS vertical-wall clipping and
        // Encroachment_L_R emission are wired and verified.
        geometry.refusals.push(UNSTEADY_ENCROACHMENT);
        for reason in plans.iter().flat_map(|plan| &plan.encroachment_errors) {
            add_reason(&mut geometry.refusals, reason);
        }
    }
    let targets = || plans.iter().flat_map(|plan| &plan.encroachment_targets);
    let unsteady_flow = plans.iter().any(|plan| plan.unsteady_flow);
    if (unsteady_flow || targets().next().is_some())
        && let Ok(rows) = records(&attributes)
    {
        if targets().next().is_some() {
            let sections: Vec<_> = rows
                .iter()
                .filter_map(|row| {
                    Some([
                        text(row, "River").ok()?,
                        text(row, "Reach").ok()?,
                        text(row, "RS").ok()?,
                    ])
                })
                .collect();
            for target in targets() {
                if let Some(reason) = unresolved_encroachment_target(target, &sections) {
                    add_reason(&mut geometry.refusals, reason);
                }
            }
        }
        if unsteady_flow
            && rows.iter().any(|row| {
                text(row, "Friction Mode")
                    .is_ok_and(|mode| FrictionMode::from_label(mode) == FrictionMode::VerticalFlow)
            })
        {
            // The section is already outside the supported friction modes.
            add_reason(
                &mut geometry.refusals,
                "vertical-variation Manning's n under an unsteady plan",
            );
        }
    }
    let mut breach_connections = plans.iter().flat_map(|plan| &plan.sa_breaches);
    if breach_connections.clone().next().is_some()
        && (ras_commander_fast_preprocess_hdf::features::has_flow_areas(hdf)
            || !crate::topology::read_topology_input(hdf, None).is_ok_and(|input| {
                breach_connections
                    .all(|name| crate::topology::has_shared_headwater_storage(&input, name))
            }))
    {
        geometry.refusals.push(SA_BREACH);
    }
    Ok(geometry)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn detects_ungaged_lateral_inflow_plan_card() {
        let plan =
            parse_plan("\u{feff}Geom File=G02\r\nUngaged Area Lateral Inflow=River,Reach,50\r\n");
        assert_eq!(plan.geometry.as_deref(), Some("g02"));
        assert!(plan.ungaged);
        assert!(!parse_plan("Ungaged Area Gage Location=Name,River,Reach,20").ungaged);
        assert!(!parse_plan("Ungaged Area Lateral Inflow= ").ungaged);
    }

    #[test]
    fn requires_agreement_on_resolved_ungaged_gage_sections() {
        let section = |rs: &str| crate::Section {
            id: rs.into(),
            reach: ["River".into(), "Reach".into()],
            rs: rs.into(),
            points: Vec::new(),
            manning: Vec::new(),
            banks: [0.0; 2],
            flow_slices: [0; 3],
            levees: [None; 2],
            grid: crate::ElevationGrid {
                start: 0.0,
                increment: 1.0,
                count: 0,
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
        };
        let sections = [section("30"), section("20.*"), section("19"), section("2")];
        let prefix = "Geom File=g02\nUngaged Area Lateral Inflow=River,Reach,50\n";
        let plan = |first, second| {
            parse_plan(&format!(
                "{prefix}Ungaged Area Gage Location=First,River,Reach,{first}\nUngaged Area Gage Location=Second,River,Reach,{second}"
            ))
        };
        let plans = [plan("20.", "2"), plan("2.0", "20.0*")];
        assert_eq!(
            common_ungaged_gages(&plans, &sections),
            Some(plans[0].gages.as_slice())
        );
        assert!(common_ungaged_gages(&[plan("20.", "2"), plan("19", "2")], &sections).is_none());
        assert!(common_ungaged_gages(&[plan("20.", "2"), plan("21", "2")], &sections).is_none());
        assert!(
            common_ungaged_gages(&[plan("20.", "2"), parse_plan("Geom File=g02")], &sections)
                .is_none()
        );
        assert!(common_ungaged_gages(&[parse_plan(prefix)], &sections).is_none());
    }

    #[test]
    fn detects_enabled_simplified_physical_breach_at_sa_connection() {
        let data = "Breach Method= 1 \r\nSimplified Physical Breach Downcutting= 11 \r\n";
        let connection = format!("Breach Loc= , , ,True,8\r\n{data}");
        assert_eq!(parse_plan(&connection).sa_breaches, ["8"]);
        assert!(
            parse_plan(&format!("{connection}Disregard all Breaches=-1"))
                .sa_breaches
                .is_empty()
        );
        assert!(
            parse_plan(&format!("Breach Loc= , , ,False,8\r\n{data}"))
                .sa_breaches
                .is_empty()
        );
        assert!(
            parse_plan(&format!("Breach Loc=River,Reach,5.4,True, \r\n{data}"))
                .sa_breaches
                .is_empty()
        );
        assert!(
            parse_plan("Breach Loc= , , ,True,8\nBreach Method=0")
                .sa_breaches
                .is_empty()
        );
        assert!(
            parse_plan(&format!(
                "Breach Loc= , , ,True,8\nBreach Loc=River,Reach,5.4,True,\n{data}"
            ))
            .sa_breaches
            .is_empty()
        );
    }

    #[test]
    fn selected_plan_validation_checks_sibling_and_geometry_reference() {
        let base =
            std::env::temp_dir().join(format!("ras-preprocess-plan-scope-{}", std::process::id()));
        let _ = fs::remove_dir_all(&base);
        let dir = base.join("model");
        let other = base.join("other");
        fs::create_dir_all(&dir).unwrap();
        fs::create_dir_all(&other).unwrap();
        let geom = dir.join("Model.g02.hdf");
        fs::write(&geom, b"").unwrap();
        let p02 = dir.join("Model.p02");
        fs::write(&p02, "Geom File=g02\n").unwrap();
        let p03_wrong_geom = dir.join("Model.p03");
        fs::write(&p03_wrong_geom, "Geom File=g01\n").unwrap();
        let p04_dup_geom = dir.join("Model.p04");
        fs::write(&p04_dup_geom, "Geom File=g01\nGeom File=g02\n").unwrap();
        let other_stem = dir.join("Other.p02");
        fs::write(&other_stem, "Geom File=g02\n").unwrap();
        let outside = other.join("Model.p02");
        fs::write(&outside, "Geom File=g02\n").unwrap();

        let ok = selected_plan_features(&geom, &p02).unwrap();
        assert_eq!(ok.geometry.as_deref(), Some("g02"));
        assert!(!ok.ungaged);

        assert!(selected_plan_features(&geom, &p03_wrong_geom).is_err());
        assert!(selected_plan_features(&geom, &p04_dup_geom).is_err());
        fs::write(&p04_dup_geom, "Geom File=g02\nGeom File=g02\n").unwrap();
        assert!(selected_plan_features(&geom, &p04_dup_geom).is_err());
        assert!(selected_plan_features(&geom, &other_stem).is_err());
        assert!(selected_plan_features(&geom, &outside).is_err());
        assert!(selected_plan_features(&geom, &dir.join("Model.p99")).is_err());

        let plan_hdf = dir.join("Model.p02.hdf");
        fs::write(&plan_hdf, b"").unwrap();
        assert!(selected_plan_features(&plan_hdf, &p02).is_ok());
        assert!(selected_plan_features(&plan_hdf, &p03_wrong_geom).is_err());

        let _ = fs::remove_dir_all(&base);
    }

    #[test]
    fn detects_unsteady_encroachment_plan_cards() {
        let base_plan = "Geom File=g01\r\nEncroach Param=-1 ,10,10, 2 \r\nEncroach River=Beaver Creek\r\nEncroach Reach=Kentwood\r\nEncroach Node=5.4\r\n       5       1     1.2\r\n";
        assert!(!parse_plan(base_plan).unsteady_encroachment);
        assert!(
            parse_plan(&format!(
                "{base_plan}Unsteady Encroach Base Plan File=p02\r\n"
            ))
            .unsteady_encroachment
        );
        assert!(
            parse_plan(&format!(
                "{base_plan}Unsteady Encroach RS=5.4     ,440,1148.06, 1 ,,,,,,\r\n"
            ))
            .unsteady_encroachment
        );
        assert!(!parse_plan("Unsteady Encroach Base Plan File= \r\n").unsteady_encroachment);
        let method1 = parse_plan(
            "Geom File=g01\r\nEncroach River=Beaver Creek\r\nEncroach Reach=Kentwood\r\nUnsteady Encroach RS=5.4     ,440,1148.06, 1 ,,,,,,\r\n",
        );
        assert!(method1.unsteady_encroachment);
        assert!(method1.unsteady_encroach_method1_only);
        assert_eq!(method1.unsteady_encroach_stations.len(), 1);
        assert_eq!(method1.unsteady_encroach_stations[0].left, 440.0);
        assert_eq!(method1.unsteady_encroach_stations[0].right, 1148.06);
    }
}
