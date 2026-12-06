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
    sa_breach: bool,
}

fn parse_plan(text: &str) -> PlanFeatures {
    let mut features = PlanFeatures::default();
    let mut at_enabled_connection = false;
    let mut physical_method = false;
    let mut disregard_breaches = false;
    for (key, value) in text.lines().filter_map(|line| line.split_once('=')) {
        let key = key.trim().trim_start_matches('\u{feff}');
        let value = value.trim();
        if key.eq_ignore_ascii_case("Geom File") {
            features.geometry = Some(value.to_ascii_lowercase());
        } else if key.eq_ignore_ascii_case("Ungaged Area Lateral Inflow") {
            features.ungaged |= !value.is_empty();
        } else if key.eq_ignore_ascii_case("Breach Loc") {
            let fields: Vec<_> = value.split(',').map(str::trim).collect();
            at_enabled_connection = matches!(fields.as_slice(), ["", "", "", enabled, name, ..]
                if enabled.eq_ignore_ascii_case("true") && !name.is_empty());
            physical_method = false;
        } else if key.eq_ignore_ascii_case("Breach Method") {
            physical_method = value == "1";
        } else if key.eq_ignore_ascii_case("Simplified Physical Breach Downcutting") {
            features.sa_breach |= at_enabled_connection && physical_method;
        } else if key.eq_ignore_ascii_case("Disregard all Breaches") {
            disregard_breaches = value == "-1" || value.eq_ignore_ascii_case("true");
        }
    }
    features.sa_breach &= !disregard_breaches;
    features
}

fn numbered_extension(extension: &str, prefix: u8) -> bool {
    matches!(extension.as_bytes(), [p, a, b]
        if p.eq_ignore_ascii_case(&prefix) && a.is_ascii_digit() && b.is_ascii_digit())
}

/// Detect unqualified 1D plan features from the associated plan text or retained native
/// geometry. A geometry HDF is shared by all sibling plans that reference it.
pub fn plan_geometry_refusals(hdf: &GeometryHdf) -> Result<Vec<&'static str>> {
    let file = hdf.file();
    if !file
        .dataset("Geometry/Cross Sections/Attributes")
        .is_ok_and(|ds| ds.shape().first().is_some_and(|&count| count > 0))
    {
        return Ok(Vec::new());
    }
    let mut ungaged = read_fixed_strings(file, "Geometry/GeomPreprocess/IBC_CON/CIBCTYP")?
        .is_some_and(|codes| codes.iter().any(|code| code.trim() == "UF"));
    let mut breach = false;
    let path = hdf.path();
    let stem = path
        .file_stem()
        .and_then(|name| name.to_str())
        .unwrap_or_default();
    let stem = stem.strip_suffix(".tmp").unwrap_or(stem);
    if let Some((project, extension)) = stem.rsplit_once('.') {
        let mut check = |plan: &Path, geometry: Option<&str>| -> Result<()> {
            let data = fs::read(plan).with_context(|| format!("reading {}", plan.display()))?;
            let features = parse_plan(&String::from_utf8_lossy(&data));
            if geometry.is_none_or(|extension| {
                features
                    .geometry
                    .as_deref()
                    .is_some_and(|g| g.eq_ignore_ascii_case(extension))
            }) {
                ungaged |= features.ungaged;
                breach |= features.sa_breach;
            }
            Ok(())
        };
        if numbered_extension(extension, b'p') {
            let plan = path.with_file_name(stem);
            if plan.is_file() {
                check(&plan, None)?;
            }
        } else if numbered_extension(extension, b'g') {
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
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
                    check(&entry.path(), Some(extension))?;
                }
            }
        }
    }
    // A standalone geometry HDF does not carry the breach plan cards. Refuse
    // the authored storage-area topology that exhibits the Skyline mismatch too.
    let shared_headwater_storage = !breach
        && !ras_commander_fast_preprocess_hdf::features::has_flow_areas(hdf)
        && file.dataset("Geometry/Storage Areas/Attributes").is_ok()
        && file.dataset("Geometry/Structures/Attributes").is_ok()
        && crate::topology::read_topology_input(hdf, None)
            .is_ok_and(|input| crate::topology::has_shared_headwater_storage(&input));
    let mut reasons = Vec::new();
    if ungaged {
        reasons.push(UNGAGED);
    }
    if breach {
        reasons.push(SA_BREACH);
    } else if shared_headwater_storage {
        reasons.push(
            "Storage area downstream of both a reach-head lateral structure and an SA/SA connection needs native 1D preprocessing",
        );
    }
    Ok(reasons)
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
    fn detects_enabled_simplified_physical_breach_at_sa_connection() {
        let data = "Breach Method= 1 \r\nSimplified Physical Breach Downcutting= 11 \r\n";
        let connection = format!("Breach Loc= , , ,True,8\r\n{data}");
        assert!(parse_plan(&connection).sa_breach);
        assert!(!parse_plan(&format!("{connection}Disregard all Breaches=-1")).sa_breach);
        assert!(!parse_plan(&format!("Breach Loc= , , ,False,8\r\n{data}")).sa_breach);
        assert!(!parse_plan(&format!("Breach Loc=River,Reach,5.4,True, \r\n{data}")).sa_breach);
        assert!(!parse_plan("Breach Loc= , , ,True,8\nBreach Method=0").sa_breach);
        assert!(
            !parse_plan(&format!(
                "Breach Loc= , , ,True,8\nBreach Loc=River,Reach,5.4,True,\n{data}"
            ))
            .sa_breach
        );
    }
}
