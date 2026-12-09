//! Production bridge admission uses the authored geometry and unsteady plan.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::{
    Component, GeometryHdf, bundle_inputs::SourceInputs, features,
};
use ras_commander_fast_preprocess_xs::{
    self as xs, PowerBody, Topology,
    bridge::{BridgeSolver, Friction, htab_requests, read_bridges, validate_flat_bridge},
};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

pub struct QualifiedBridge {
    pub name: String,
    info: Vec<[i32; 2]>,
    values: Vec<[f32; 2]>,
    inputs: SourceInputs,
    plan: PathBuf,
    plan_bytes: Vec<u8>,
}

pub fn qualify(
    hdf: &GeometryHdf,
    plan: Option<&Path>,
    power_body: PowerBody,
    report_path: Option<&Path>,
) -> Result<Option<QualifiedBridge>> {
    let features = features::scan(hdf)?;
    if features.count(Component::Bridges) != 1
        || features.count(Component::RiverReaches) != 1
        || features.count(Component::CrossSections) == 0
        || features.features.iter().any(|feature| {
            feature.count != 0
                && !matches!(
                    feature.component,
                    Component::RiverReaches | Component::CrossSections | Component::Bridges
                )
        })
    {
        return Ok(None);
    }

    let root = hdf.root_attributes()?;
    if root.file_version.as_deref() != Some(crate::scope::XS_FILE_VERSION)
        || root.is_us_customary() != Some(true)
        || !hdf.area_names().map_or(true, |areas| areas.is_empty())
    {
        return Ok(None);
    }
    let build = || -> Result<QualifiedBridge> {
        let inputs = SourceInputs::capture_with_bridge(hdf)?;
        let (plan, plan_bytes) = read_plan(hdf.path(), plan)?;
        let plan_text = String::from_utf8_lossy(&plan_bytes);
        ensure!(
            crate::bridge_htab::authored_friction(&plan_text)?
                .is_none_or(|method| method == "Average Conveyance"),
            "requires Average Conveyance bridge friction"
        );
        ensure!(
            !has_active_encroachment(&plan_text),
            "encroached bridge plans are outside the qualified scope"
        );
        validate_flat_bridge(hdf)?;
        let requests = htab_requests(hdf)?;
        let [request] = requests.as_slice() else {
            anyhow::bail!("expected one bridge table request");
        };
        let mut geometry = read_bridges(hdf, Friction::AverageConveyance)?;
        ensure!(geometry.len() == 1 && geometry[0].0 == request.name);
        let (name, bridge) = geometry.pop().expect("one bridge");
        ensure!(
            !name.is_empty() && !name.contains('/') && !matches!(name.as_str(), "." | ".."),
            "invalid structure group name"
        );
        let bridge = bridge?;
        ensure!(
            !bridge.has_pier_caps(),
            "widening pier caps are outside the qualified scope"
        );
        xs::set_power_body(power_body);
        let mut solver = BridgeSolver::new(&bridge, false)?;
        let free = solver.free_flow(request.free_flow_points)?;
        let submerged =
            solver.submerged(&free, request.curves, request.curve_points, request.tw_max)?;
        let stored = solver.stored_curves(&free, &submerged, request.curve_points as usize + 200);
        ensure!(
            stored.len() == request.curves as usize,
            "incomplete submerged family"
        );
        let (mut info, mut values) = (Vec::new(), Vec::new());
        for (flow, headwater) in std::iter::once((&free.flow, &free.headwater))
            .chain(stored.iter().map(|curve| (&curve.q, &curve.h)))
        {
            ensure!(
                flow.len() == headwater.len()
                    && !flow.is_empty()
                    && flow.iter().chain(headwater).all(|value| value.is_finite()),
                "incomplete or nonfinite bridge curve"
            );
            info.push([i32::try_from(values.len())?, i32::try_from(flow.len())?]);
            values.extend(flow.iter().zip(headwater).map(|(&q, &w)| [q, w]));
        }
        let product = QualifiedBridge {
            name,
            info,
            values,
            inputs,
            plan,
            plan_bytes,
        };
        product.check_inputs(hdf)?;
        Ok(product)
    };
    match build() {
        Ok(bridge) => Ok(Some(bridge)),
        Err(error) => {
            let message = format!(
                "refused: {}: bridges: {error:#} (nothing was written)",
                hdf.path().display()
            );
            let report = json!({
                "status": "refused", "wrote": false, "command": "all", "geometry": hdf.path(),
                "refused": {"reason": "1d-bridges-refused", "message": message,
                            "components": features.features.iter().filter(|f| f.component == Component::Bridges).collect::<Vec<_>>()},
            });
            if let Some(path) = report_path {
                std::fs::write(path, serde_json::to_vec_pretty(&report)?)?;
            }
            Err(crate::scope::Refused { report, message }.into())
        }
    }
}

impl QualifiedBridge {
    pub fn check_inputs(&self, hdf: &GeometryHdf) -> Result<()> {
        ensure!(
            self.inputs == SourceInputs::capture_with_bridge(hdf)?
                && self.plan_bytes == std::fs::read(&self.plan)?,
            "authored bridge inputs changed during computation"
        );
        Ok(())
    }

    pub fn inputs(&self) -> &SourceInputs {
        &self.inputs
    }

    pub fn summary(&self) -> Value {
        json!({"structure": self.name, "free_flow_points": self.info[0][1],
               "submerged_curves": self.info.len() - 1, "rows": self.values.len()})
    }

    pub fn write_bundle(&self, out: &Path, topology: &Topology) -> Result<Value> {
        let id = |leaf: &str| {
            let path = format!("{}/IBC_CON/{leaf}", xs::GEOM_PREPROCESS);
            let dataset = topology
                .products
                .iter()
                .find(|p| p.path == path)
                .context("missing generated bridge connectivity")?;
            ensure!(dataset.shape == [1], "expected one internal boundary");
            Ok::<_, anyhow::Error>(i32::from_le_bytes(dataset.bytes.as_slice().try_into()?))
        };
        let internal_boundary = id("IBCIX")?;
        let solver_station = id("N2IBC")?;
        let info_file = "bridge-info.bin";
        let values_file = "bridge-values.bin";
        std::fs::write(
            out.join(info_file),
            self.info
                .iter()
                .flatten()
                .flat_map(|value| value.to_le_bytes())
                .collect::<Vec<_>>(),
        )?;
        std::fs::write(
            out.join(values_file),
            self.values
                .iter()
                .flatten()
                .flat_map(|value| value.to_le_bytes())
                .collect::<Vec<_>>(),
        )?;
        Ok(json!({
            "structure": self.name,
            "plan": {"path": self.plan, "sha256": format!("{:x}", Sha256::digest(&self.plan_bytes))},
            "internal_boundary": internal_boundary,
            "solver_station": solver_station,
            "info": {"file": info_file, "shape": [self.info.len(), 2], "dtype": "<i4"},
            "values": {"file": values_file, "shape": [self.values.len(), 2], "dtype": "<f4"},
        }))
    }
}

fn numbered_suffix(ext: &str, first: u8) -> bool {
    let bytes = ext.as_bytes();
    bytes.len() == 3
        && bytes[0].eq_ignore_ascii_case(&first)
        && bytes[1..].iter().all(u8::is_ascii_digit)
}

fn references_geometry(plan: &str, extension: &str) -> bool {
    let field = |prefix: &str| {
        let mut values = plan
            .lines()
            .filter_map(|line| line.trim_start().strip_prefix(prefix));
        let value = values.next()?;
        values.next().is_none().then_some(value.trim())
    };
    field("Geom File=").is_some_and(|value| value.eq_ignore_ascii_case(extension))
        && field("Flow File=").is_some_and(|ext| numbered_suffix(ext, b'u'))
}

fn read_plan(hdf: &Path, specified: Option<&Path>) -> Result<(PathBuf, Vec<u8>)> {
    let geom = crate::xs_htab::sibling_text_geometry(hdf).context("expected a .g##.hdf path")?;
    let stem = geom.file_stem().context("invalid geometry name")?;
    let suffix = geom
        .extension()
        .and_then(|name| name.to_str())
        .context("missing geometry suffix")?;
    let parent = geom
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
        .canonicalize()?;
    let is_candidate = |path: &Path| {
        path.file_stem() == Some(stem)
            && path
                .extension()
                .and_then(|name| name.to_str())
                .is_some_and(|ext| numbered_suffix(ext, b'p'))
    };
    if let Some(path) = specified {
        let path = path.canonicalize()?;
        let bytes = std::fs::read(&path)?;
        ensure!(
            path.parent() == Some(parent.as_path())
                && is_candidate(&path)
                && references_geometry(&String::from_utf8_lossy(&bytes), suffix),
            "the supplied unsteady plan must reference this sibling geometry"
        );
        return Ok((path, bytes));
    }
    let mut result = None;
    for entry in parent.read_dir()? {
        let path = entry?.path();
        if is_candidate(&path) && path.is_file() {
            let bytes = std::fs::read(&path)?;
            if references_geometry(&String::from_utf8_lossy(&bytes), suffix) {
                ensure!(
                    result.is_none(),
                    "multiple unsteady plans reference this geometry; specify --plan"
                );
                result = Some((path, bytes));
            }
        }
    }
    result.context("no sibling unsteady plan references this geometry")
}

fn has_active_encroachment(plan_text: &str) -> bool {
    let normalized_lines: Vec<&str> = plan_text
        .lines()
        .map(|line| line.trim_start_matches(|c: char| c.is_whitespace() || c == '\u{feff}'))
        .collect();
    normalized_lines.iter().any(|line| {
        line.split_once('=').is_some_and(|(key, value)| {
            let key = key.trim();
            let value = value.trim();
            if key.eq_ignore_ascii_case("Unsteady Encroach Base Plan File")
                || key.eq_ignore_ascii_case("Unsteady Encroach RS")
            {
                !value.is_empty()
            } else if key.eq_ignore_ascii_case("Encroach Param") {
                value.split(',').next().map(str::trim) != Some("-1")
            } else {
                false
            }
        })
    }) || {
        let normalized = normalized_lines.join("\n");
        xs::bridge::encroach::encroachment_nodes(&normalized)
            .iter()
            .any(|node| node.method == 1)
    }
}

#[cfg(test)]
mod tests {
    use super::{has_active_encroachment, references_geometry};

    #[test]
    fn plan_must_reference_the_geometry_once_and_use_unsteady_flow() {
        let plan = "Geom File=g04\r\nFlow File=u02\r\n";
        assert!(references_geometry(plan, "g04"));
        assert!(!references_geometry(plan, "g03"));
        assert!(!references_geometry(&plan.replace("u02", "f02"), "g04"));
        assert!(!references_geometry(
            &format!("{plan}Flow File=f02\n"),
            "g04"
        ));
    }

    #[test]
    fn bridge_encroachment_guard_admits_disabled_base_plan_and_refuses_active_forms() {
        let disabled_base = concat!(
            "Geom File=g01\r\n",
            "Flow File=u01\r\n",
            "Encroach Param=-1 ,10,10, 2 \r\n",
            "Encroach River=Beaver Creek    \r\n",
            "Encroach Reach=Kentwood        \r\n",
            "Encroach Node=5.4     \r\n",
            "       5       1     1.2\r\n",
        );
        assert!(!has_active_encroachment(disabled_base));

        let unsteady_encroached = format!(
            "{disabled_base}Unsteady Encroach Base Plan File=p02\r\nUnsteady Encroach RS=5.4 ,440,1148.06, 1 ,,,,,,\r\n"
        );
        assert!(has_active_encroachment(&unsteady_encroached));

        let active_param = disabled_base.replace("Encroach Param=-1", "Encroach Param= 0");
        assert!(has_active_encroachment(&active_param));

        let method_one_node =
            disabled_base.replace("       5       1     1.2", "       1     100     200");
        assert_ne!(method_one_node, disabled_base);
        assert!(has_active_encroachment(&method_one_node));

        let indented_method_one = method_one_node.replace("Encroach Node=", "  Encroach Node=");
        assert_ne!(indented_method_one, method_one_node);
        assert!(has_active_encroachment(&indented_method_one));
    }
}
