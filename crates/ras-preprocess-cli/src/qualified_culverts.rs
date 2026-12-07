//! Admission and compilation of qualified 7.0.2 unsteady culverts.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::{Component, GeometryHdf, features, one_d_writeback};
use ras_commander_fast_preprocess_xs::{
    self as xs, PowerBody,
    bridge::SectionHydraulics,
    culvert::{self, Family},
};
use serde_json::{Value, json};

pub struct Qualified {
    pub name: String,
    pub family: Family,
    inputs: AuthoredFiles,
}

struct AuthoredFiles {
    plan: PathBuf,
    plan_sha256: String,
    geometry: PathBuf,
    geometry_sha256: String,
}

impl AuthoredFiles {
    fn capture(plan: PathBuf, geometry: PathBuf) -> Result<Self> {
        Ok(Self {
            plan_sha256: one_d_writeback::file_sha256(&plan)?,
            geometry_sha256: one_d_writeback::file_sha256(&geometry)?,
            plan,
            geometry,
        })
    }

    fn verify(&self) -> Result<()> {
        ensure!(
            one_d_writeback::file_sha256(&self.plan)? == self.plan_sha256,
            "authored culvert plan changed: {}",
            self.plan.display()
        );
        ensure!(
            one_d_writeback::file_sha256(&self.geometry)? == self.geometry_sha256,
            "authored culvert text geometry changed: {}",
            self.geometry.display()
        );
        Ok(())
    }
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
                    && ext.as_bytes()[0].eq_ignore_ascii_case(&b'p')
                    && ext[1..].bytes().all(|b| b.is_ascii_digit())
            })
        && field("Geom File=") == Some(extension)
        && field("Flow File=").is_some_and(|ext| {
            ext.len() == 3
                && ext.as_bytes()[0].eq_ignore_ascii_case(&b'u')
                && ext[1..].bytes().all(|b| b.is_ascii_digit())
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
                        && ext.as_bytes()[0].eq_ignore_ascii_case(&b'p')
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
        || features.count(Component::RiverReaches) != 1
        || features.count(Component::CrossSections) == 0
        || !features.features.iter().all(|f| {
            f.count == 0
                || f.component == Component::Culverts
                || matches!(
                    f.component,
                    Component::RiverReaches
                        | Component::CrossSections
                        | Component::StorageAreas
                        | Component::LateralStructures
                        | Component::StorageAreaConnections
                )
        })
    {
        return Ok(None);
    }

    let compute = || -> Result<Qualified> {
        let root = hdf.root_attributes()?;
        ensure!(
            root.file_version.as_deref() == Some(crate::scope::XS_FILE_VERSION)
                && root.is_us_customary() == Some(true)
                && hdf.area_names().map_or(true, |areas| areas.is_empty()),
            "qualified culverts require HEC-RAS 7.0.2 US-customary 1D geometry"
        );
        culvert::validate_authored_scope(hdf)?;
        let text_geometry = crate::xs_htab::sibling_text_geometry(hdf.path())
            .context("missing sibling authored geometry")?;
        let (plan, plan_text) = read_plan(&text_geometry, plan)?;
        let inputs = AuthoredFiles::capture(plan, text_geometry)?;
        ensure!(
            std::fs::read_to_string(&inputs.plan)? == plan_text,
            "authored culvert plan changed during qualification"
        );
        let geometry = xs::read_geometry(hdf)?;
        let mut authored = culvert::read_culverts_from_plan(hdf, &[], &geometry, &inputs.plan)?;
        ensure!(
            authored.len() == 1,
            "exactly one decoded culvert is required"
        );
        let (name, culvert) = authored.pop().expect("one decoded culvert");
        let culvert = culvert?;
        let section = |id: &str| {
            let section = geometry
                .sections
                .iter()
                .find(|s| s.id == id)
                .with_context(|| format!("missing culvert approach {id}"))?;
            SectionHydraulics::new(section)
        };
        xs::set_power_body(PowerBody::L9);
        culvert::approach::reset_last_depth();
        culvert::reset_group_state();
        let downstream = section(&culvert.downstream_section)?;
        let upstream = section(&culvert.upstream_section)?;
        let family = culvert::generate_family(&culvert, &downstream, &upstream)?;
        inputs.verify()?;
        Ok(Qualified {
            name,
            family,
            inputs,
        })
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
    pub fn verify_inputs(&self) -> Result<()> {
        self.inputs.verify()
    }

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
        Ok(json!({"bundle": "culverts", "structure": self.name, "curves": self.family.info.len()}))
    }
}

#[cfg(test)]
pub(crate) fn test_qualified(plan: PathBuf, geometry: PathBuf) -> Qualified {
    let inputs = AuthoredFiles::capture(plan, geometry).unwrap();
    Qualified {
        name: "River, Reach (20)".to_owned(),
        family: Family {
            info: vec![[0, 2]],
            values: vec![[0.0, 5.0], [10.0, 6.0]],
            free: Vec::new(),
            point_solves: 0,
            solved: Vec::new(),
            tailwaters: Vec::new(),
        },
        inputs,
    }
}
