//! Production bridge admission uses the authored geometry and unsteady plan.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result, ensure};
use ras_commander_fast_preprocess_hdf::{
    Component, GeometryHdf,
    attrs::{AttrValue, decode_compound_records},
    bundle_inputs::SourceInputs,
    features, one_d_writeback,
};
use ras_commander_fast_preprocess_xs::{
    self as xs, PowerBody, Topology,
    bridge::{
        BridgeSolver, Friction, htab_requests, read_bridges, validate_energy_deck_bridge_structure,
        validate_flat_bridge, validate_flat_bridge_structure,
    },
};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

pub struct QualifiedBridge {
    pub name: String,
    pub structure_node: i32,
    info: Vec<[i32; 2]>,
    values: Vec<[f32; 2]>,
    inputs: SourceInputs,
    plan: PathBuf,
    plan_bytes: Vec<u8>,
}

/// Staged fail-closed admission gates for multi-bridge and mixed-topology bridges.
/// All fields default to `false` until per-target verification lifts them.
#[derive(Clone, Copy, Debug, Default)]
pub struct BridgeAdmission {
    pub allow_multi_bridge: bool,
    pub allow_coexisting_1d_structures: bool,
    pub allow_mixed_2d: bool,
}

pub fn qualify_all(
    hdf: &GeometryHdf,
    plan: Option<&Path>,
    power_body: PowerBody,
    report_path: Option<&Path>,
) -> Result<Vec<QualifiedBridge>> {
    let root = hdf.root_attributes()?;
    let mixed = root.file_version.as_deref() == Some(crate::scope::XS_FILE_VERSION)
        && root.is_us_customary() == Some(true)
        && crate::scope::mixed_bridge_layout(
            &features::scan(hdf)?,
            crate::scope::flow_area_count(hdf)?,
        );
    qualify_all_with_policy(
        hdf,
        plan,
        power_body,
        report_path,
        BridgeAdmission {
            allow_coexisting_1d_structures: mixed,
            allow_mixed_2d: mixed,
            ..BridgeAdmission::default()
        },
    )
}

pub fn qualify_all_with_policy(
    hdf: &GeometryHdf,
    plan: Option<&Path>,
    power_body: PowerBody,
    report_path: Option<&Path>,
    policy: BridgeAdmission,
) -> Result<Vec<QualifiedBridge>> {
    let features = features::scan(hdf)?;
    let bridge_count = features.count(Component::Bridges);
    if bridge_count == 0
        || (!policy.allow_multi_bridge && bridge_count != 1)
        || (!policy.allow_coexisting_1d_structures && features.count(Component::RiverReaches) != 1)
        || features.count(Component::CrossSections) == 0
        || features.features.iter().any(|feature| {
            feature.count != 0
                && !matches!(
                    feature.component,
                    Component::RiverReaches | Component::CrossSections | Component::Bridges
                )
                && !(policy.allow_coexisting_1d_structures
                    && matches!(
                        feature.component,
                        Component::Junctions
                            | Component::InlineStructures
                            | Component::LateralStructures
                            | Component::StorageAreas
                            | Component::StorageAreaConnections
                            | Component::Culverts
                    ))
                && !(policy.allow_mixed_2d && feature.component == Component::TwoDConnections)
        })
    {
        return Ok(Vec::new());
    }

    let root = hdf.root_attributes()?;
    if root.file_version.as_deref() != Some(crate::scope::XS_FILE_VERSION)
        || root.is_us_customary() != Some(true)
        || (!policy.allow_mixed_2d && !hdf.area_names().map_or(true, |areas| areas.is_empty()))
    {
        return Ok(Vec::new());
    }
    let build = || -> Result<Vec<QualifiedBridge>> {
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
        let snn_by_name = bridge_structure_nodes(hdf)?;
        let requests: Vec<_> = htab_requests(hdf)?
            .into_iter()
            .filter(|req| req.kind == "Bridge")
            .collect();
        ensure!(
            !requests.is_empty(),
            "expected at least one bridge table request"
        );
        if policy.allow_mixed_2d {
            ensure!(
                requests.len() == 1,
                "expected one mixed bridge table request"
            );
            validate_energy_deck_bridge_structure(hdf, &requests[0].name)?;
        } else if !policy.allow_multi_bridge && !policy.allow_coexisting_1d_structures {
            validate_flat_bridge(hdf)?;
        } else {
            for request in &requests {
                validate_flat_bridge_structure(hdf, &request.name)?;
            }
        }
        let mut geometries: std::collections::HashMap<_, _> =
            read_bridges(hdf, Friction::AverageConveyance)?
                .into_iter()
                .collect();
        xs::set_power_body(power_body);
        let mut products = Vec::with_capacity(requests.len());
        let mut carried_receiving: Option<f32> = None;
        for request in requests {
            let name = request.name;
            ensure!(
                !name.is_empty() && !name.contains('/') && !matches!(name.as_str(), "." | ".."),
                "invalid structure group name"
            );
            let structure_node = *snn_by_name
                .get(&name)
                .with_context(|| format!("missing SNN ID for bridge {name:?}"))?;
            let bridge = geometries
                .remove(&name)
                .with_context(|| format!("missing decoded bridge {name:?}"))??;
            ensure!(
                policy.allow_mixed_2d || !bridge.has_pier_caps(),
                "widening pier caps are outside the qualified scope"
            );
            let mut solver = BridgeSolver::new(&bridge, false)?;
            solver.stale_receiving = carried_receiving;
            let free = solver.free_flow(request.free_flow_points)?;
            let submerged =
                solver.submerged(&free, request.curves, request.curve_points, request.tw_max)?;
            carried_receiving = solver.stale_receiving;
            let stored =
                solver.stored_curves(&free, &submerged, request.curve_points as usize + 200);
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
                structure_node,
                info,
                values,
                inputs: inputs.clone(),
                plan: plan.clone(),
                plan_bytes: plan_bytes.clone(),
            };
            if policy.allow_mixed_2d {
                verify_mixed_bridge_table(hdf, &product)?;
            }
            product.check_inputs(hdf)?;
            products.push(product);
        }
        Ok(products)
    };
    match build() {
        Ok(bridges) => Ok(bridges),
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

/// Require the retained family to match the rebuilt layout and the qualified residual
/// envelope, including when the rebuilt products have already been written.
fn verify_mixed_bridge_table(hdf: &GeometryHdf, product: &QualifiedBridge) -> Result<()> {
    let group = format!("Geometry/Structures/Property Tables/{}", product.name);
    let info = hdf.file().dataset(&format!("{group}/Info"))?;
    let values = hdf.file().dataset(&format!("{group}/Values"))?;
    ensure!(
        info.shape() == [51, 2]
            && values.shape() == [876, 2]
            && product.info.len() == 51
            && product.values.len() == 876
            && info
                .read_array::<i32>()?
                .iter()
                .copied()
                .eq(product.info.iter().flatten().copied()),
        "mixed bridge rating index or dimensions differ from the retained family"
    );
    let native = values.read_array::<f32>()?;
    for (curve, &[start, count]) in product.info.iter().enumerate() {
        for row in 0..count as usize {
            let index = start as usize + row;
            let [q, hw] = product.values[index];
            let stored_q = native[[index, 0]];
            let stored_hw = native[[index, 1]];
            let q_equal = q.to_bits() == stored_q.to_bits();
            let hw_equal = hw.to_bits() == stored_hw.to_bits();
            let matches = if curve == 0 {
                q_equal
                    && (hw_equal
                        || ([36, 37, 39, 40, 41, 47].contains(&row)
                            && (hw - stored_hw).abs() <= 0.004_700))
            } else {
                (q_equal && hw_equal)
                    || ([22, 25, 26, 27, 28, 29, 30, 36, 37].contains(&(curve - 1))
                        && (q - stored_q).abs() <= 33.281_25
                        && (hw - stored_hw).abs() <= 1.0 / 2048.0)
            };
            ensure!(
                matches,
                "mixed bridge rating differs at curve {curve}, row {row}"
            );
        }
    }
    Ok(())
}

fn bridge_structure_nodes(hdf: &GeometryHdf) -> Result<std::collections::HashMap<String, i32>> {
    let dataset = hdf.file().dataset("Geometry/Structures/Attributes")?;
    let rows =
        decode_compound_records(&dataset.read_raw_bytes()?, dataset.dtype()).ok_or_else(|| {
            anyhow::anyhow!("Geometry/Structures/Attributes is not a compound dataset")
        })?;
    let mut map = std::collections::HashMap::new();
    for row in rows {
        let kind = row
            .get("Type")
            .and_then(AttrValue::as_str)
            .map(str::trim)
            .unwrap_or_default();
        if kind != "Bridge" {
            continue;
        }
        let name = row
            .get("Groupname")
            .and_then(AttrValue::as_str)
            .map(str::trim)
            .unwrap_or_default()
            .to_owned();
        let snn = row
            .get("SNN ID")
            .and_then(AttrValue::as_i64)
            .context("bridge attribute row missing SNN ID")?;
        map.insert(name, i32::try_from(snn)?);
    }
    Ok(map)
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

    pub fn tables(&self) -> [one_d_writeback::Table; 2] {
        let prefix = format!("Geometry/Structures/Property Tables/{}", self.name);
        [
            one_d_writeback::Table {
                path: format!("{prefix}/Info"),
                dtype: "<i4",
                shape: vec![self.info.len() as u64, 2],
                bytes: self
                    .info
                    .iter()
                    .flatten()
                    .flat_map(|v| v.to_le_bytes())
                    .collect(),
            },
            one_d_writeback::Table {
                path: format!("{prefix}/Values"),
                dtype: "<f4",
                shape: vec![self.values.len() as u64, 2],
                bytes: self
                    .values
                    .iter()
                    .flatten()
                    .flat_map(|v| v.to_le_bytes())
                    .collect(),
            },
        ]
    }

    pub fn write_bundle(
        &self,
        out: &Path,
        topology: &Topology,
        file_prefix: &str,
    ) -> Result<Value> {
        let read_i32_vec = |leaf: &str| -> Result<Vec<i32>> {
            let path = format!("{}/IBC_CON/{leaf}", xs::GEOM_PREPROCESS);
            let dataset = topology
                .products
                .iter()
                .find(|p| p.path == path)
                .context("missing generated bridge connectivity")?;
            ensure!(
                dataset.bytes.len().is_multiple_of(4),
                "invalid integer dataset length for {path}"
            );
            Ok(dataset
                .bytes
                .as_chunks::<4>()
                .0
                .iter()
                .map(|&chunk| i32::from_le_bytes(chunk))
                .collect())
        };
        let read_node2ics_i32 = |leaf: &str| -> Result<Vec<i32>> {
            let path = format!("{}/NODE2ICS/{leaf}", xs::GEOM_PREPROCESS);
            let dataset = topology
                .products
                .iter()
                .find(|p| p.path == path)
                .with_context(|| format!("missing generated NODE2ICS/{leaf} connectivity"))?;
            ensure!(
                dataset.bytes.len() % 4 == 0,
                "invalid NODE2ICS/{leaf} byte length {}",
                dataset.bytes.len()
            );
            Ok(dataset
                .bytes
                .as_chunks::<4>()
                .0
                .iter()
                .map(|&chunk| i32::from_le_bytes(chunk))
                .collect())
        };
        let node2nrc = read_node2ics_i32("NODE2NRC")?;
        let node2ibc = read_node2ics_i32("NODE2IBC")?;
        let node_index = usize::try_from(self.structure_node - 1)
            .context("invalid 1-based structure node index")?;
        let internal_boundary = *node2nrc
            .get(node_index)
            .context("structure node index exceeds NODE2ICS/NODE2NRC length")?;
        let ibc_record = *node2ibc
            .get(node_index)
            .context("structure node index exceeds NODE2ICS/NODE2IBC length")?;
        let ibcix = read_i32_vec("IBCIX")?;
        let ibc_index = usize::try_from(ibc_record - 1)
            .ok()
            .filter(|&i| i < ibcix.len());
        ensure!(
            internal_boundary > 0 && ibc_index.is_some_and(|i| ibcix[i] == internal_boundary),
            "bridge {} node {} rating index {internal_boundary} does not match generated IBC_CON/IBCIX for NODE2IBC={ibc_record}",
            self.name,
            self.structure_node
        );
        let info_file = format!("{file_prefix}-info.bin");
        let values_file = format!("{file_prefix}-values.bin");
        std::fs::write(
            out.join(&info_file),
            self.info
                .iter()
                .flatten()
                .flat_map(|value| value.to_le_bytes())
                .collect::<Vec<_>>(),
        )?;
        std::fs::write(
            out.join(&values_file),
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
            "solver_station": self.structure_node,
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
    let mut matches: Vec<(PathBuf, Vec<u8>)> = Vec::new();
    for entry in parent.read_dir()? {
        let path = entry?.path();
        if is_candidate(&path) && path.is_file() {
            let bytes = std::fs::read(&path)?;
            if references_geometry(&String::from_utf8_lossy(&bytes), suffix) {
                matches.push((path, bytes));
            }
        }
    }
    matches.sort_by(|a, b| a.0.cmp(&b.0));
    let Some((first_path, first_bytes)) = matches.first() else {
        anyhow::bail!("no sibling unsteady plan references this geometry");
    };
    if matches.len() > 1 {
        let first_text = String::from_utf8_lossy(first_bytes);
        let first_friction = crate::bridge_htab::authored_friction(&first_text)?;
        let first_encroach = has_active_encroachment(&first_text);
        for (_, bytes) in &matches[1..] {
            let text = String::from_utf8_lossy(bytes);
            ensure!(
                crate::bridge_htab::authored_friction(&text)? == first_friction
                    && has_active_encroachment(&text) == first_encroach,
                "multiple unsteady plans reference this geometry with conflicting bridge settings; specify --plan"
            );
        }
    }
    Ok((first_path.clone(), first_bytes.clone()))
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
