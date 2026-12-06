//! Plan inputs that can change the authored 1D geometry before preprocessing.

use std::{fs, path::Path};

use anyhow::{Context, Result};
use ras_commander_fast_preprocess_hdf::{GeometryHdf, landcover::read_fixed_strings};

const UNGAGED: &str = "Ungaged Area Lateral Inflow needs native 1D preprocessing";
const SA_BREACH: &str =
    "Simplified Physical Breach at a storage-area connection needs native 1D preprocessing";

#[derive(Default)]
struct PlanFeatures {
    geometry: Option<String>,
    ungaged: bool,
    sa_breaches: Vec<String>,
    gages: Vec<[String; 3]>,
    invalid_gage: bool,
}

fn parse_plan(text: &str) -> PlanFeatures {
    let mut features = PlanFeatures::default();
    let mut enabled_connection = None;
    let mut physical_method = false;
    let mut disregard_breaches = false;
    for (key, value) in text.lines().filter_map(|line| line.split_once('=')) {
        let key = key.trim().trim_start_matches('\u{feff}');
        let value = value.trim();
        if key.eq_ignore_ascii_case("Geom File") {
            features.geometry = Some(value.to_ascii_lowercase());
        } else if key.eq_ignore_ascii_case("Ungaged Area Lateral Inflow") {
            features.ungaged |= !value.is_empty();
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

fn common_ungaged_gages(plans: &[PlanFeatures]) -> Option<&[[String; 3]]> {
    let first = plans.first()?;
    (!first.gages.is_empty()
        && plans
            .iter()
            .all(|plan| plan.ungaged && !plan.invalid_gage && plan.gages == first.gages))
    .then_some(first.gages.as_slice())
}

fn supports_ungaged_geometry(hdf: &GeometryHdf, gages: &[[String; 3]]) -> Result<()> {
    anyhow::ensure!(
        hdf.root_attributes()?.is_us_customary() == Some(true),
        "ungaged inflow support uses US customary reach lengths"
    );
    let mut geometry = crate::read_geometry(hdf)?;
    let mut topology = crate::read_topology_input(hdf, None)?;
    crate::apply_ungaged_inflows(&mut geometry, &mut topology, gages)
}

/// Plan-dependent geometry inputs and any features that must be preprocessed natively.
#[derive(Default)]
pub struct PlanGeometry {
    pub ungaged_gages: Vec<[String; 3]>,
    pub refusals: Vec<&'static str>,
}

/// Resolve plan features once before compiling 1D tables. A geometry HDF can be
/// shared by several plans, which must agree on the ungaged-area gages.
pub fn plan_geometry(hdf: &GeometryHdf) -> Result<PlanGeometry> {
    let file = hdf.file();
    if !file
        .dataset("Geometry/Cross Sections/Attributes")
        .is_ok_and(|ds| ds.shape().first().is_some_and(|&count| count > 0))
    {
        return Ok(PlanGeometry::default());
    }
    let plans = associated_plans(hdf.path())?;
    let ungaged = plans.iter().any(|plan| plan.ungaged)
        || read_fixed_strings(file, "Geometry/GeomPreprocess/IBC_CON/CIBCTYP")?
            .is_some_and(|codes| codes.iter().any(|code| code.trim() == "UF"));
    let mut geometry = PlanGeometry::default();
    if ungaged {
        match common_ungaged_gages(&plans) {
            Some(gages) if supports_ungaged_geometry(hdf, gages).is_ok() => {
                geometry.ungaged_gages = gages.to_vec();
            }
            _ => geometry.refusals.push(UNGAGED),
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
    fn requires_agreement_between_plans_using_the_same_geometry() {
        let complete = "Geom File=g02\nUngaged Area Lateral Inflow=River,Reach,50\nUngaged Area Gage Location=Gage,River,Reach,20.";
        let plans = [parse_plan(complete), parse_plan(complete)];
        assert_eq!(
            common_ungaged_gages(&plans).unwrap(),
            [["River".to_owned(), "Reach".to_owned(), "20.".to_owned()]]
        );
        assert!(
            common_ungaged_gages(&[parse_plan(complete), parse_plan("Geom File=g02")]).is_none()
        );
        assert!(
            common_ungaged_gages(&[parse_plan("Ungaged Area Lateral Inflow=River,Reach,50")])
                .is_none()
        );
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
}
