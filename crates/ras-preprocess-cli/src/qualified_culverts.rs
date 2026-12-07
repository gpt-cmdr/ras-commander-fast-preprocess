//! Admission of retained 7.0.2 unsteady culvert geometries with solver evidence.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::{Component, GeometryHdf, features, one_d_writeback};
use ras_commander_fast_preprocess_xs::{
    self as xs, PowerBody,
    bridge::SectionHydraulics,
    culvert::{self, Family, NativeFamily, Shape},
};
use serde_json::{Value, json};

// Authored .g## inputs from the public HEC-RAS examples that passed both full
// geometry comparison and Windows unsteady solver handoff. A different layout
// needs its own evidence, even if it has the same number and shape of barrels.
const QUALIFIED_GEOMETRIES: [&str; 2] = [
    "b9d83a44a618212cd4579c1ee21399e778db583ee197e5445c568fc706f6c5af", // Beav_Culvert.g01
    "6514895d044cf16b7520829fa737277326c29c274cc270c30c3abf90931909e6", // BeaverSALeak.g01
];

pub struct Qualified {
    pub name: String,
    pub family: Family,
}

fn is_unsteady_plan(path: &Path, stem: &str, extension: &str, text: &str) -> bool {
    let field = |prefix| {
        text.lines()
            .find_map(|line| line.strip_prefix(prefix))
            .map(str::trim)
    };
    path.file_stem().and_then(|s| s.to_str()) == Some(stem)
        && path
            .extension()
            .and_then(|s| s.to_str())
            .is_some_and(|ext| {
                ext.len() == 3
                    && ext.starts_with('p')
                    && ext[1..].bytes().all(|b| b.is_ascii_digit())
            })
        && field("Geom File=") == Some(extension)
        && field("Flow File=").is_some_and(|ext| {
            ext.len() == 3 && ext.starts_with('u') && ext[1..].bytes().all(|b| b.is_ascii_digit())
        })
}

fn read_plan(geometry: &Path, specified: Option<&Path>) -> Result<(PathBuf, String)> {
    let stem = geometry
        .file_stem()
        .and_then(|v| v.to_str())
        .context("invalid geometry stem")?;
    let extension = geometry
        .extension()
        .and_then(|v| v.to_str())
        .context("missing geometry extension")?;
    let parent = geometry
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if let Some(path) = specified {
        let path = path.canonicalize()?;
        let text = std::fs::read_to_string(&path)?;
        ensure!(
            path.parent() == Some(parent.canonicalize()?.as_path())
                && is_unsteady_plan(&path, stem, extension, &text),
            "the authored unsteady plan must reference this sibling geometry"
        );
        return Ok((path, text));
    }

    let mut found = None;
    for entry in parent.read_dir()? {
        let path = entry?.path();
        if path.file_stem().and_then(|v| v.to_str()) != Some(stem)
            || !path
                .extension()
                .and_then(|v| v.to_str())
                .is_some_and(|ext| {
                    ext.len() == 3
                        && ext.starts_with('p')
                        && ext[1..].bytes().all(|b| b.is_ascii_digit())
                })
        {
            continue;
        }
        let text = std::fs::read_to_string(&path)?;
        if is_unsteady_plan(&path, stem, extension, &text) {
            ensure!(
                found.is_none(),
                "multiple authored unsteady plans reference this geometry; specify --plan"
            );
            found = Some((path, text));
        }
    }
    found.context("no authored unsteady plan references this geometry")
}

pub fn qualify(
    hdf: &GeometryHdf,
    plan: Option<&Path>,
    command: &str,
    report_path: Option<&Path>,
) -> Result<Option<Qualified>> {
    let features = features::scan(hdf)?;
    if features.count(Component::Culverts) != 1
        || features.count(Component::CrossSections) == 0
        || !features.features.iter().all(|f| {
            f.count == 0
                || f.component == Component::Culverts
                || crate::scope::XS_COMPONENTS.contains(&f.component)
        })
    {
        return Ok(None);
    }

    let Some(text_geometry) =
        crate::xs_htab::sibling_text_geometry(hdf.path()).filter(|path| path.is_file())
    else {
        return Ok(None);
    };
    let sha = one_d_writeback::file_sha256(&text_geometry)?;
    if !QUALIFIED_GEOMETRIES.contains(&sha.as_str()) {
        return Ok(None);
    }
    let compute = || -> Result<Qualified> {
        one_d_writeback::check_geometry(hdf)?;
        ensure!(
            hdf.root_attributes()?.is_us_customary() == Some(true)
                && hdf.area_names().map_or(true, |areas| areas.is_empty()),
            "qualified culverts require US-customary 1D geometry"
        );
        let (plan, plan_text) = read_plan(&text_geometry, plan)?;
        let geometry = xs::read_geometry(hdf)?;
        let mut authored = culvert::read_culverts_from_plan(hdf, &[], &geometry, &plan)?;
        ensure!(
            authored.len() == 1,
            "exactly one decoded culvert is required"
        );
        let (name, culvert) = authored.pop().expect("one decoded culvert");
        let culvert = culvert?;
        ensure!(
            matches!(culvert.groups.as_slice(), [group] if group.run.barrel.shape() == Shape::Box),
            "qualified layouts have one box barrel group"
        );
        let section = |id: &str| {
            let section = geometry
                .sections
                .iter()
                .find(|s| s.id == id)
                .with_context(|| format!("missing culvert approach {id}"))?;
            SectionHydraulics::new(section)
        };
        let native = NativeFamily::read(hdf, &name)?;
        xs::set_power_body(PowerBody::L9);
        culvert::approach::reset_last_depth();
        culvert::reset_group_state();
        let downstream = section(&culvert.downstream_section)?;
        let upstream = section(&culvert.upstream_section)?;
        let family = culvert::generate_family(&culvert, &downstream, &upstream)?;
        ensure!(
            family.info == native.info
                && family.values.len() == native.values.len()
                && family
                    .values
                    .iter()
                    .zip(&native.values)
                    .all(|(a, b)| a.map(f32::to_bits) == b.map(f32::to_bits)),
            "generated culvert family differs from the completed geometry"
        );
        ensure!(
            one_d_writeback::file_sha256(&text_geometry)? == sha
                && std::fs::read_to_string(&plan)? == plan_text,
            "authored culvert inputs changed during computation"
        );
        Ok(Qualified { name, family })
    };
    compute()
        .map(Some)
        .map_err(|error| refused(hdf.path(), command, report_path, &error))
}

pub fn refused(
    path: &Path,
    command: &str,
    report_path: Option<&Path>,
    error: &anyhow::Error,
) -> anyhow::Error {
    let message = format!(
        "refused: {}: culverts: {error:#}; preprocess this geometry with native HEC-RAS (nothing was written)",
        path.display()
    );
    let report = json!({
        "status": "refused", "command": command, "geometry": path, "wrote": false,
        "refused": {
            "reason": "1d-culverts-refused", "message": message,
            "components": [{"id": "culverts"}],
        },
    });
    if let Some(path) = report_path
        && let Err(error) = std::fs::write(
            path,
            serde_json::to_vec_pretty(&report).expect("JSON value serializes"),
        )
    {
        return error.into();
    }
    crate::scope::Refused { report, message }.into()
}

impl Qualified {
    pub fn tables(&self) -> [one_d_writeback::Table; 2] {
        let prefix = format!("Geometry/Structures/Property Tables/{}", self.name);
        [
            one_d_writeback::Table {
                path: format!("{prefix}/Info"),
                dtype: "<i4",
                shape: vec![self.family.info.len() as u64, 2],
                bytes: self
                    .family
                    .info
                    .iter()
                    .flatten()
                    .flat_map(|x| x.to_le_bytes())
                    .collect(),
            },
            one_d_writeback::Table {
                path: format!("{prefix}/Values"),
                dtype: "<f4",
                shape: vec![self.family.values.len() as u64, 2],
                bytes: self
                    .family
                    .values
                    .iter()
                    .flatten()
                    .flat_map(|x| x.to_le_bytes())
                    .collect(),
            },
        ]
    }

    pub fn write_bundle(&self, path: &Path, geometry: &Path) -> Result<Value> {
        crate::culvert_htab::write_bundle(path, geometry, [(&self.name, &self.family)], &[])?;
        Ok(
            json!({"bundle": "culverts", "structure": self.name, "curves_bitwise": self.family.info.len()}),
        )
    }
}
