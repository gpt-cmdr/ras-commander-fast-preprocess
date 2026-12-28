use std::{collections::BTreeMap, path::PathBuf};

use anyhow::{Context, Result, ensure};
use clap::Parser;
use ras_commander_fast_preprocess_hdf::bundle_inputs::SourceInputs;
use ras_commander_fast_preprocess_hdf::features::{self, Component};
use ras_commander_fast_preprocess_hdf::{AttrValue, GeometryHdf, attrs::decode_compound_records};
use ras_commander_fast_preprocess_xs::{PROPERTY_TABLES, VALUE_COLUMNS, XSEC_PROPERTIES};
use serde::Serialize;
use serde_json::{Value, json};

const FLOW_DISTRIBUTION: &str = "Geometry/Cross Sections/Flow Distribution";
// Slice datasets in the order of `SliceRow` outputs compared below.
const SLICE_DATASETS: [&str; 6] = [
    "Area",
    "Conveyance",
    "Flow Normalized Velocity Factor",
    "Flow Normalized Shear Factor",
    "Top Width",
    "Wetted Perimeter",
];

#[derive(Parser)]
pub struct Args {
    /// Native 7.0.1 or 7.0.2 geometry or plan HDF, opened read-only.
    pub hdf: PathBuf,
    /// Compare individual computed values with the native HTAB datasets (7.0.1 or 7.0.2).
    #[arg(long)]
    pub compare: bool,
    /// Include the sections with omitted legacy horizontal roughness rows in the comparison report.
    #[arg(long, requires = "compare", conflicts_with = "out")]
    compare_missing_roughness: bool,
    /// Native power-routine class: `host` follows the HEC-RAS 7.0.2 CPU
    /// dispatch on this machine, `l9` is the AVX2/FMA class and `legacy` is
    /// the class of hosts without usable AVX2 and FMA.
    #[arg(long, default_value = "host")]
    pub power_body: ras_commander_fast_preprocess_xs::PowerBody,
    /// Plain-text `.g##` geometry for the junction endpoint order. Defaults
    /// to the geometry HDF's sibling without the `.hdf` extension.
    #[arg(long)]
    pub text_geometry: Option<PathBuf>,
    /// Write every 1D cross-section dataset (7.0.2) to a new bundle directory
    /// (`manifest.json` plus one raw little-endian file per dataset) for
    /// `scripts/xs_tables/write_back.py`. Refuses, writing nothing, when any
    /// section, cell, junction or slice section is refused.
    #[arg(long)]
    pub out: Option<PathBuf>,
    /// Authored .p## plan for 1D plan-dependent geometry resolution. Defaults to sibling plan
    /// discovery.
    #[arg(long)]
    pub plan: Option<PathBuf>,
}

#[derive(Default, Serialize)]
struct Bits {
    compared: usize,
    unequal: usize,
    max_absolute: f64,
}

impl Bits {
    fn integer(&mut self, actual: i32, expected: i32) {
        self.record(
            actual == expected,
            (f64::from(actual) - f64::from(expected)).abs(),
        );
    }

    fn float(&mut self, actual: f32, expected: f32) {
        self.record(
            actual.to_bits() == expected.to_bits(),
            (f64::from(actual) - f64::from(expected)).abs(),
        );
    }

    fn record(&mut self, equal: bool, error: f64) {
        self.compared += 1;
        self.unequal += usize::from(!equal);
        self.max_absolute = self.max_absolute.max(error);
    }

    fn merge(mut self, part: &Self) -> Self {
        self.compared += part.compared;
        self.unequal += part.unequal;
        self.max_absolute = self.max_absolute.max(part.max_absolute);
        self
    }
}

fn stats_value(count: usize, stats: Bits) -> Value {
    let status = if stats.compared != count {
        "partial"
    } else if stats.unequal > 0 {
        "different"
    } else {
        "bitwise"
    };
    json!({
        "status": status, "native_elements": count, "compared": stats.compared,
        "unequal": stats.unequal, "max_absolute": stats.max_absolute,
    })
}

fn xsec_value_stats(
    native_elements: usize,
    columns: &[Bits; VALUE_COLUMNS],
    row_count_mismatches: usize,
) -> Value {
    let mut values = stats_value(
        native_elements,
        columns.iter().fold(Bits::default(), Bits::merge),
    );
    values["columns"] = json!(columns);
    values["row_count_mismatches"] = json!(row_count_mismatches);
    if row_count_mismatches > 0 && values["status"] == "bitwise" {
        values["status"] = json!("different");
    }
    if values["status"] != "bitwise" {
        values["reason"] = json!("cross-section hydraulics require native preprocessing");
    }
    values
}

/// The root `File Version` the 1D kernel reproduces.
pub const FILE_VERSION: &str = "HEC-RAS 7.0.2 October 2026";

fn check_file_version(file_version: Option<&str>, writes_bundle: bool) -> Result<()> {
    if writes_bundle {
        ensure!(
            file_version == Some(FILE_VERSION),
            "xs-htab bundle output requires HEC-RAS 7.0.2; found {file_version:?}"
        );
    } else {
        ensure!(
            matches!(
                file_version,
                Some(crate::version::V701 | crate::version::V702)
            ),
            "xs-htab comparison requires HEC-RAS 7.0.1 or 7.0.2; found {file_version:?}"
        );
    }
    Ok(())
}

/// The plain-text geometry beside a `.g##.hdf`, unless one is given.
fn text_geometry_path(args: &Args) -> Option<PathBuf> {
    args.text_geometry
        .clone()
        .or_else(|| sibling_text_geometry(&args.hdf))
}

#[cfg(test)]
mod comparison_roughness_tests {
    use super::*;

    #[test]
    fn roughness_comparison_cannot_write_a_bundle() {
        let options = ["xs-htab", "geometry.g01.hdf", "--compare-missing-roughness"];
        assert!(Args::try_parse_from(options).is_err());
        assert!(Args::try_parse_from(options.into_iter().chain(["--compare"])).is_ok());
        assert!(
            Args::try_parse_from(options.into_iter().chain(["--compare", "--out", "bundle"]))
                .is_err()
        );
    }
}

pub fn run(args: &Args) -> Result<()> {
    ensure!(
        args.compare || args.out.is_some(),
        "nothing to do: give --compare and/or --out"
    );
    if let Some(out) = &args.out {
        ensure!(
            !out.exists()
                || out
                    .read_dir()
                    .map(|mut d| d.next().is_none())
                    .unwrap_or(false),
            "{} exists and is not empty",
            out.display()
        );
    }
    let hdf = GeometryHdf::open(&args.hdf)?;
    let ungaged_gages =
        crate::scope::enforce_1d_plan_geometry(&hdf, args.plan.as_deref(), "xs-htab")?;
    let attrs = hdf.root_attributes()?;
    check_file_version(attrs.file_version.as_deref(), args.out.is_some())?;
    ras_commander_fast_preprocess_xs::set_power_body(args.power_body);
    if let Some(out) = &args.out {
        compute(
            &hdf,
            &args.hdf,
            args.text_geometry.clone(),
            args.power_body,
            &ungaged_gages,
            false,
        )?
        .write(out, false)?;
        if !args.compare {
            return Ok(());
        }
    }
    let (mut geometry, normalized_roughness) =
        ras_commander_fast_preprocess_xs::read_geometry_with_roughness_omissions(&hdf)?;
    let file = hdf.file();
    let mut products = BTreeMap::new();
    let connectivity_report =
        compare_connectivity(&hdf, args, &mut products, &mut geometry, &ungaged_gages)?;
    let info_key = format!("{PROPERTY_TABLES}/XSEC Info");
    let value_key = format!("{PROPERTY_TABLES}/XSEC Value");
    let native_info = file.dataset(&info_key)?;
    // One row per cross section, then one per inline structure.
    let htab_sections = ras_commander_fast_preprocess_xs::htab_sections(&geometry);
    ensure!(
        native_info.shape() == [htab_sections.len() as u64, 3],
        "native XSEC Info does not have one 3-column row per section and inline structure"
    );
    let native_info = native_info.read_array::<i32>()?.into_raw_vec_and_offset().0;
    let native_rows = file.dataset(&value_key)?;
    ensure!(
        matches!(native_rows.shape(), [_, cols] if *cols == VALUE_COLUMNS as u64),
        "native XSEC Value does not have {VALUE_COLUMNS} columns"
    );
    let native_rows = native_rows.read_array::<f32>()?.into_raw_vec_and_offset().0;
    let mut columns: [Bits; VALUE_COLUMNS] = Default::default();
    let mut info_stats: [Bits; 3] = Default::default();
    let mut section_reports = Vec::new();
    let mut expected_offset = Some(0i32);
    let mut row_count_mismatches = 0;
    let downstream_cells = ras_commander_fast_preprocess_xs::downstream_cell_values(&geometry);

    for ((section, native_index), downstream_cell) in htab_sections
        .iter()
        .copied()
        .zip(native_info.chunks_exact(3))
        .zip(&downstream_cells)
    {
        let begin = usize::try_from(native_index[0])?
            .checked_mul(VALUE_COLUMNS)
            .context("XSEC Value start overflows")?;
        let size = usize::try_from(native_index[1])?
            .checked_mul(VALUE_COLUMNS)
            .context("XSEC Value length overflows")?;
        let end = begin
            .checked_add(size)
            .context("XSEC Value range overflows")?;
        let native = native_rows
            .get(begin..end)
            .context("XSEC Info points outside XSEC Value")?;
        info_stats[2].integer(*downstream_cell, native_index[2]);
        match ras_commander_fast_preprocess_xs::cross_section_grid(section) {
            Ok(elevations) => {
                let count = i32::try_from(elevations.len())?;
                if let Some(offset) = expected_offset {
                    info_stats[0].integer(offset, native_index[0]);
                    expected_offset = Some(
                        offset
                            .checked_add(count)
                            .context("XSEC row index overflows")?,
                    );
                }
                info_stats[1].integer(count, native_index[1]);
                for (elevation, row) in elevations.iter().zip(native.chunks_exact(VALUE_COLUMNS)) {
                    columns[0].float(*elevation, row[0]);
                }
            }
            Err(error) => {
                expected_offset = None;
                section_reports
                    .push(json!({"section": section.id, "grid_error": error.to_string()}));
            }
        }

        if geometry
            .unsupported
            .contains(&"units other than US Customary")
        {
            continue;
        }
        match ras_commander_fast_preprocess_xs::cross_section_rows(section) {
            Ok(rows) => {
                row_count_mismatches += usize::from(rows.len() != size / VALUE_COLUMNS);
                let feature_classes = section_features(section);
                let mut stats = Bits::default();
                let mut columns_by_section: [Bits; VALUE_COLUMNS - 1] = Default::default();
                for (actual, native) in rows.iter().zip(native.chunks_exact(VALUE_COLUMNS)) {
                    for (column, (&a, &b)) in actual.iter().zip(native).enumerate().skip(1) {
                        columns[column].float(a, b);
                        stats.float(a, b);
                        columns_by_section[column - 1].float(a, b);
                    }
                }
                section_reports.push(
                    json!({"section": section.id, "native_rows": native_index[1],
                    "rust_rows": rows.len(), "hydraulic_values": stats,
                    "features": feature_classes,
                    "production_refusal": section.unqualified_hydraulics().map(|(code, _)| code),
                    "unequal_by_hydraulic_column": columns_by_section.map(|column| column.unequal)}),
                );
            }
            Err(error) => section_reports.push(json!({
                "section": section.id, "features": section_features(section),
                "production_refusal": section.unqualified_hydraulics().map(|(code, _)| code),
                "refused": format!("{error:#}")
            })),
        }
    }

    let mut info = stats_value(
        native_info.len(),
        info_stats.iter().fold(Bits::default(), Bits::merge),
    );
    info["columns"] = json!(info_stats);
    products.insert(info_key, info);
    products.insert(
        value_key,
        xsec_value_stats(native_rows.len(), &columns, row_count_mismatches),
    );
    for (name, actual) in ras_commander_fast_preprocess_xs::float_properties(&geometry.sections) {
        let key = format!("{XSEC_PROPERTIES}/{name}");
        let ds = file.dataset(&key)?;
        let expected = ds.read_array::<f32>()?;
        ensure!(
            ds.shape() == [actual.len() as u64],
            "unexpected native {name} shape: {:?}",
            ds.shape()
        );
        let mut stats = Bits::default();
        for (&a, &b) in actual.iter().zip(expected.iter()) {
            stats.float(a, b);
        }
        products.insert(key, stats_value(expected.len(), stats));
    }

    compare_storage_properties(&hdf, &geometry.sections, &mut products)?;
    for name in ["Manning Flow Table", "Manning Seasonal Table"] {
        let key = format!("{XSEC_PROPERTIES}/{name}");
        let ds = file.dataset(&key)?;
        let expected = ds.read_array::<i32>()?;
        ensure!(
            ds.shape() == [geometry.sections.len() as u64],
            "unexpected native {name} shape: {:?}",
            ds.shape()
        );
        let mut stats = Bits::default();
        for (section, &native) in geometry.sections.iter().zip(&expected) {
            if !section.unsupported.contains(&"Manning's n friction mode") {
                stats.integer(0, native);
            }
        }
        products.insert(key, stats_value(expected.len(), stats));
    }
    compare_cells(&hdf, &geometry, &mut products)?;
    let text_geometry = text_geometry_path(args);
    compare_junction_cells(&hdf, &geometry, text_geometry.as_deref(), &mut products)?;
    compare_flow_distribution(&hdf, &geometry.sections, &mut products)?;

    for group in [PROPERTY_TABLES, XSEC_PROPERTIES, FLOW_DISTRIBUTION] {
        let Ok(group_handle) = file.group(group) else {
            continue;
        };
        let (_, datasets) = group_handle.member_names()?;
        for name in datasets {
            let key = format!("{group}/{name}");
            if let std::collections::btree_map::Entry::Vacant(entry) = products.entry(key) {
                let ds = file.dataset(entry.key())?;
                let reason = match group {
                    FLOW_DISTRIBUTION => {
                        "flow-distribution hydraulic slices require native preprocessing"
                    }
                    PROPERTY_TABLES => {
                        "junction-cell or unsupported reach-cell layout requires native preprocessing"
                    }
                    _ => "cross-section property requires native preprocessing",
                };
                entry.insert(json!({"status": "unimplemented", "native_shape": ds.shape(), "reason": reason}));
            }
        }
    }
    let mut report = json!({
        "stage": "xs-htab", "status": "unqualified", "file_version": attrs.file_version,
        "input": args.hdf, "power_body": args.power_body.name(), "section_count": geometry.sections.len(),
        "unsupported_geometry": geometry.unsupported, "connectivity": connectivity_report,
        "notices": [], "corrections": [], "datasets": products, "sections": section_reports,
    });
    if args.compare_missing_roughness {
        report["comparison_missing_roughness_sections"] = json!(normalized_roughness);
    }
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

/// Compare the compiled connectivity and `Polygon Area` with the native datasets. A
/// refused compilation is recorded with its reasons. Returns the summary record.
fn compare_connectivity(
    hdf: &GeometryHdf,
    args: &Args,
    products: &mut BTreeMap<String, Value>,
    geometry: &mut ras_commander_fast_preprocess_xs::Geometry,
    ungaged_gages: &[[String; 3]],
) -> Result<Value> {
    let text = match text_geometry_path(args) {
        Some(path) if path.is_file() => Some(std::fs::read_to_string(path)?),
        _ => None,
    };
    // Compute past the qualification refusals, so unqualified components are compared
    // too; the refusals are reported beside the result.
    let mut input =
        match ras_commander_fast_preprocess_xs::read_topology_input(hdf, text.as_deref()) {
            Ok(input) => input,
            Err(error) => return Ok(json!({"status": "error", "error": format!("{error:#}")})),
        };
    if !ungaged_gages.is_empty() {
        ras_commander_fast_preprocess_xs::apply_ungaged_inflows(
            geometry,
            &mut input,
            ungaged_gages,
        )?;
    }
    let layouts = match text.as_deref() {
        Some(text) => ras_commander_fast_preprocess_xs::junction_layouts(text)?,
        None => Vec::new(),
    };
    let refusals = ras_commander_fast_preprocess_xs::topology_refusals(&input, &layouts);
    let topology =
        match ras_commander_fast_preprocess_xs::compile_topology_unchecked(&input, &layouts) {
            Ok(t) => t,
            Err(error) => {
                return Ok(
                    json!({"status": "error", "error": format!("{error:#}"), "refused": refusals}),
                );
            }
        };
    let polygon_area = ras_commander_fast_preprocess_xs::polygon_areas(hdf)?;
    let mut rows = ras_commander_fast_preprocess_xs::compare_topology(hdf, &topology)?;
    if let Some(area) = polygon_area {
        let only = ras_commander_fast_preprocess_xs::Topology {
            products: vec![area],
            ..Default::default()
        };
        rows.extend(ras_commander_fast_preprocess_xs::compare_topology(
            hdf, &only,
        )?);
    }
    let mut bitwise = 0usize;
    for (path, detail) in &rows {
        let status = if detail == "bitwise" {
            bitwise += 1;
            "bitwise"
        } else if detail.starts_with("missing")
            || detail.starts_with("native only")
            || detail.starts_with("group missing")
        {
            "inventory"
        } else {
            "different"
        };
        products.insert(path.clone(), json!({"status": status, "detail": detail}));
    }
    Ok(json!({
        "status": if bitwise == rows.len() { "bitwise" } else { "different" },
        "compared": rows.len(), "bitwise": bitwise,
        "nodes": topology.nodes, "internal_boundaries": topology.internal_boundaries,
        "solver_rows": topology.rows, "qualified": refusals.is_empty(), "refused": refusals,
    }))
}

/// The 1D tables of a geometry, computed before anything is written.
pub struct OneD {
    pub geometry_hdf: PathBuf,
    pub text_geometry: Option<PathBuf>,
    pub power_body: ras_commander_fast_preprocess_xs::PowerBody,
    authored_section_ids: Vec<String>,
    junctions: Vec<String>,
    inline_count: usize,
    pub tables: ras_commander_fast_preprocess_xs::Tables,
    /// The compiled solver connectivity (workstream S2).
    pub topology: ras_commander_fast_preprocess_xs::Topology,
    /// `Geometry/Storage Areas/Polygon Area`, when the geometry has storage areas.
    pub polygon_area: Option<ras_commander_fast_preprocess_xs::Product>,
    storage_ratings: Vec<Value>,
    pub read_seconds: f64,
    pub compute_seconds: f64,
    source_inputs: SourceInputs,
}

/// The plain-text geometry beside a `.g##.hdf`.
pub fn sibling_text_geometry(g_hdf: &std::path::Path) -> Option<PathBuf> {
    let name = g_hdf.file_name()?.to_str()?.strip_suffix(".hdf")?;
    name.rsplit_once('.')
        .is_some_and(|(_, ext)| ext.starts_with('g'))
        .then(|| g_hdf.with_file_name(name))
}

const STRUCTURE_TABLES: &str = "Geometry/Structures/Property Tables";

/// The native preprocessor emits an empty rating-family group for these inline forms.
/// Inline culvert groups without a rating family (`Use RC Family = 0`, `HTAB RC Count = 0`)
/// are evaluated by the solver at runtime and emit no structure property tables.
fn inline_form_refusal(row: &BTreeMap<String, AttrValue>) -> Option<&'static str> {
    if row.get("Mode").and_then(AttrValue::as_str).map(str::trim) != Some("") {
        return Some("expected the inline weir or gated spillway mode");
    }
    for field in [
        "Use RC Family",
        "Use Override HTabIBCurves",
        "HTAB RC Count",
    ] {
        if row.get(field).and_then(AttrValue::as_i64) != Some(0) {
            return Some(field);
        }
    }
    None
}

pub(crate) fn structure_rows(hdf: &GeometryHdf) -> Result<Vec<BTreeMap<String, AttrValue>>> {
    let Ok(ds) = hdf.file().dataset("Geometry/Structures/Attributes") else {
        return Ok(Vec::new());
    };
    Ok(decode_compound_records(&ds.read_raw_bytes()?, ds.dtype()).unwrap_or_default())
}

fn structure_text<'a>(row: &'a BTreeMap<String, AttrValue>, name: &str) -> &'a str {
    row.get(name)
        .and_then(AttrValue::as_str)
        .unwrap_or_default()
        .trim()
}

fn collect_storage_ratings(
    hdf: &GeometryHdf,
    rows: &[BTreeMap<String, AttrValue>],
    mixed: bool,
) -> (
    Vec<String>,
    Vec<ras_commander_fast_preprocess_xs::culvert::StorageRatingRequest>,
) {
    let mut reasons = Vec::new();
    let mut requests: Vec<ras_commander_fast_preprocess_xs::culvert::StorageRatingRequest> =
        Vec::new();
    for (index, row) in rows.iter().enumerate().filter(|(_, row)| {
        structure_text(row, "Type") == "Connection"
            && structure_text(row, "US Type") == "SA"
            && structure_text(row, "DS Type") == "SA"
    }) {
        let integer = |name: &str| row.get(name).and_then(AttrValue::as_i64).unwrap_or(0);
        // Native evaluates a Weir/Gate/Culverts connection with Use RC Family through a
        // rating family (Structures/Property Tables), culverts or not.
        let family =
            structure_text(row, "Mode") == "Weir/Gate/Culverts" && integer("Use RC Family") != 0;
        if family || integer("Culvert Groups") > 0 {
            if !mixed
                && let Ok(request) =
                    ras_commander_fast_preprocess_xs::culvert::StorageRatingRequest::read(
                        hdf, index,
                    )
                && !requests
                    .iter()
                    .any(|existing| existing.name == request.name)
            {
                requests.push(request);
                continue;
            }
            reasons.push(format!(
                "sa-connections: connection {} is evaluated through a rating family, which the engine does not compute",
                structure_text(row, "Connection")
            ));
        }
    }
    (reasons, requests)
}

/// Inline forms whose native preprocessing products this engine cannot reproduce.
pub(crate) fn inline_refusals(
    hdf: &GeometryHdf,
    inline_count: u64,
    rows: &[BTreeMap<String, AttrValue>],
) -> Result<Vec<String>> {
    inline_refusals_with_policy(hdf, inline_count, rows, &[], false)
}

pub(crate) fn inline_refusals_with_policy(
    hdf: &GeometryHdf,
    inline_count: u64,
    rows: &[BTreeMap<String, AttrValue>],
    qualified_rating_groups: &[String],
    allow_mixed_inline: bool,
) -> Result<Vec<String>> {
    let mut reasons = inline_row_refusals(inline_count, rows);
    if inline_count > 0 {
        let has_2d = hdf.area_names().is_ok_and(|areas| !areas.is_empty());
        if has_2d && !allow_mixed_inline {
            reasons.push(
                "inline-structures: mixed 1D/2D geometries require native preprocessing".into(),
            );
        }
        if let Ok(group) = hdf.file().group(STRUCTURE_TABLES) {
            let (groups, datasets) = group.member_names()?;
            let (_, qualified_storage) = collect_storage_ratings(hdf, rows, has_2d);
            let unexpected_group = groups.iter().any(|g| {
                !qualified_storage.iter().any(|r| r.name == *g)
                    && !qualified_rating_groups.iter().any(|name| name == g)
            });
            if unexpected_group || !datasets.is_empty() {
                reasons.push("inline-structures: existing structure rating tables require native preprocessing".into());
            }
        }
    }
    Ok(reasons)
}

fn inline_row_refusals(inline_count: u64, rows: &[BTreeMap<String, AttrValue>]) -> Vec<String> {
    let mut reasons = Vec::new();
    let mut inline_rows = 0;
    for row in rows
        .iter()
        .filter(|row| structure_text(row, "Type") == "Inline")
    {
        inline_rows += 1;
        if let Some(reason) = inline_form_refusal(row) {
            reasons.push(format!(
                "inline-structures: {}: {reason}",
                structure_text(row, "Groupname")
            ));
        }
    }
    if inline_rows != inline_count {
        reasons.push("inline-structures: matching HDF structure attributes are required".into());
    }
    reasons
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum MixedMode<'a> {
    Qualified,
    QualifiedBridge(&'a str),
    Comparison,
}

fn replay_structure_refusals(
    hdf: &GeometryHdf,
    rows: &[BTreeMap<String, AttrValue>],
    inline_count: u64,
    qualified_bridge: Option<&str>,
) -> Result<Vec<String>> {
    let mut reasons = inline_row_refusals(inline_count, rows);
    for row in rows {
        let kind = structure_text(row, "Type");
        let upstream = structure_text(row, "US Type");
        let downstream = structure_text(row, "DS Type");
        let weir_only = structure_text(row, "Mode") == "Weir/Gate/Culverts"
            && [
                "Culvert Groups",
                "Gate Groups",
                "Use RC Family",
                "Use Override HTabIBCurves",
            ]
            .iter()
            .all(|field| row.get(*field).and_then(AttrValue::as_i64) == Some(0));
        let supported = match (qualified_bridge, kind) {
            (Some(bridge), "Bridge") => {
                upstream == "XS" && downstream == "XS" && structure_text(row, "Groupname") == bridge
            }
            (Some(_), "Lateral") => weir_only && upstream == "XS" && downstream == "SA",
            (Some(_), "Connection") => false,
            (_, "Bridge" | "Inline") => upstream == "XS" && downstream == "XS",
            (_, "Lateral") => weir_only && upstream == "XS" && matches!(downstream, "SA" | "2D"),
            (_, "Connection") => {
                weir_only && matches!(upstream, "SA" | "2D") && matches!(downstream, "SA" | "2D")
            }
            _ => false,
        };
        if !supported {
            reasons.push(format!(
                "{}: structure layout is outside mixed river scope",
                structure_text(row, "Groupname")
            ));
        }
    }
    if let Ok(group) = hdf.file().group(STRUCTURE_TABLES) {
        let (groups, datasets) = group.member_names()?;
        if !datasets.is_empty()
            || groups.iter().any(|group| {
                !qualified_bridge.map_or_else(
                    || {
                        rows.iter().any(|row| {
                            structure_text(row, "Type") == "Bridge"
                                && structure_text(row, "Groupname") == group
                        })
                    },
                    |bridge| group == bridge,
                )
            })
        {
            reasons.push(
                "mixed river comparison cannot leave a non-bridge rating family uncomputed".into(),
            );
        }
    }
    Ok(reasons)
}

/// Structure and storage-area products that a 1D bundle would otherwise leave stale.
fn structure_refusals(
    hdf: &GeometryHdf,
    mixed: Option<MixedMode<'_>>,
    storage_associations_computed: bool,
) -> Result<(
    Vec<String>,
    Vec<ras_commander_fast_preprocess_xs::culvert::StorageRatingRequest>,
)> {
    let features = features::scan(hdf)?;
    let inline_count = features.count(Component::InlineStructures);
    let rows = structure_rows(hdf)?;
    let mut reasons = match mixed {
        Some(MixedMode::Comparison) => replay_structure_refusals(hdf, &rows, inline_count, None)?,
        Some(MixedMode::QualifiedBridge(bridge)) => {
            replay_structure_refusals(hdf, &rows, inline_count, Some(bridge))?
        }
        _ => inline_refusals(hdf, inline_count, &rows)?,
    };
    if features.count(Component::PumpStations) > 0
        && !hdf
            .file()
            .dataset("Geometry/Pump Stations/Attributes")
            .is_ok_and(|table| table.shape().first().copied().unwrap_or(0) > 0)
    {
        reasons.push("pump-stations: the pump attributes are missing from the HDF".to_owned());
    }
    let (storage_reasons, storage_ratings) = collect_storage_ratings(hdf, &rows, mixed.is_some());
    reasons.extend(storage_reasons);
    let file = hdf.file();
    if mixed == Some(MixedMode::Qualified) {
        for row in &rows {
            if structure_text(row, "Type") != "Lateral"
                || structure_text(row, "Mode") != "Weir/Gate/Culverts"
                || structure_text(row, "US Type") != "XS"
                || structure_text(row, "DS Type") != "2D"
                || ["Culvert Groups", "Gate Groups", "Use RC Family"]
                    .iter()
                    .any(|field| row.get(*field).and_then(AttrValue::as_i64) != Some(0))
            {
                reasons.push(format!(
                    "mixed lateral {}: qualification covers weir-only links from a cross section to the mesh",
                    structure_text(row, "RS")
                ));
            }
        }
        if let Ok(group) = file.group(STRUCTURE_TABLES) {
            let (groups, datasets) = group.member_names()?;
            if !groups.is_empty() || !datasets.is_empty() {
                reasons.push(
                    "mixed lateral structures with separate rating tables require native preprocessing".into(),
                );
            }
        }
    }
    if !storage_associations_computed
        && let Ok(group) = file.group(ras_commander_fast_preprocess_xs::STORAGE_AREAS)
    {
        let (groups, _) = group.member_names()?;
        if !groups.is_empty() {
            reasons.push(format!(
                "storage-areas: association tables ({}) are not computed",
                groups.join(", ")
            ));
        }
    }
    Ok((reasons, storage_ratings))
}

pub(crate) fn verify_mixed_structure_scope(hdf: &GeometryHdf) -> Result<()> {
    let (reasons, _) = structure_refusals(hdf, Some(MixedMode::Qualified), false)?;
    if !reasons.is_empty() {
        return Err(ras_commander_fast_preprocess_xs::Refused { reasons }.into());
    }
    Ok(())
}

/// Compute every 1D dataset of a geometry. Refuses ([`ras_commander_fast_preprocess_xs::Refused`]) when
/// any section, cell, junction or slice section is refused, or a structure or storage-area
/// product is outside the engine. Selects `power_body` first.
pub fn compute(
    hdf: &GeometryHdf,
    g_hdf: &std::path::Path,
    text_geometry: Option<PathBuf>,
    power_body: ras_commander_fast_preprocess_xs::PowerBody,
    ungaged_gages: &[[String; 3]],
    storage_associations_computed: bool,
) -> Result<OneD> {
    compute_with_scope(
        hdf,
        g_hdf,
        text_geometry,
        power_body,
        None,
        ungaged_gages,
        storage_associations_computed,
    )
}

pub(crate) fn compute_mixed(
    hdf: &GeometryHdf,
    g_hdf: &std::path::Path,
    text_geometry: Option<PathBuf>,
    power_body: ras_commander_fast_preprocess_xs::PowerBody,
    mode: MixedMode<'_>,
) -> Result<OneD> {
    compute_with_scope(
        hdf,
        g_hdf,
        text_geometry,
        power_body,
        Some(mode),
        &[],
        false,
    )
}

fn compute_with_scope(
    hdf: &GeometryHdf,
    g_hdf: &std::path::Path,
    text_geometry: Option<PathBuf>,
    power_body: ras_commander_fast_preprocess_xs::PowerBody,
    mixed: Option<MixedMode<'_>>,
    ungaged_gages: &[[String; 3]],
    storage_associations_computed: bool,
) -> Result<OneD> {
    use ras_commander_fast_preprocess_xs as xs;
    let source_inputs = SourceInputs::capture(hdf)?;
    let (reasons, storage_request) = structure_refusals(hdf, mixed, storage_associations_computed)?;
    if !reasons.is_empty() {
        return Err(ras_commander_fast_preprocess_xs::Refused { reasons }.into());
    }
    let text_path = text_geometry.or_else(|| sibling_text_geometry(g_hdf));
    let text = match &text_path {
        Some(path) if path.is_file() => Some(
            std::fs::read_to_string(path)
                .with_context(|| format!("reading the text geometry {}", path.display()))?,
        ),
        _ => None,
    };
    // Validate authored connectivity first so malformed structure and storage
    // tables retain their diagnostic even if cross-section data is absent.
    let started = std::time::Instant::now();
    let mut input = xs::read_topology_input(hdf, text.as_deref())?;
    let layouts = match text.as_deref() {
        Some(text) => xs::junction_layouts(text)?,
        None => Vec::new(),
    };
    xs::set_power_body(power_body);
    let read_geometry = || -> Result<_> {
        let geometry = xs::read_geometry(hdf)?;
        let ids = geometry
            .sections
            .iter()
            .map(|section| section.id.clone())
            .collect();
        Ok((geometry, ids))
    };
    let expanded = if mixed.is_none() && !ungaged_gages.is_empty() {
        let (mut geometry, ids) = read_geometry()?;
        xs::apply_ungaged_inflows(&mut geometry, &mut input, ungaged_gages)?;
        Some((geometry, ids))
    } else {
        None
    };
    let (topology, polygon_area) = if mixed == Some(MixedMode::Comparison) {
        (
            xs::compile_topology_unchecked(&input, &layouts)?,
            xs::polygon_areas(hdf)?,
        )
    } else if mixed.is_some() {
        let topology = xs::compile_topology_with_policy(
            &input,
            &layouts,
            xs::TopologyAdmission {
                mesh_laterals: true,
                reach_2d_endpoints: matches!(mixed, Some(MixedMode::QualifiedBridge(_))),
                ..Default::default()
            },
        )?;
        let reasons: Vec<_> = xs::compare_topology(hdf, &topology)?
            .into_iter()
            .filter(|(_, status)| status != "bitwise")
            .map(|(path, status)| format!("{path}: {status}"))
            .collect();
        if !reasons.is_empty() {
            return Err(xs::Refused { reasons }.into());
        }
        (topology, xs::polygon_areas(hdf)?)
    } else {
        (
            xs::compile_topology(&input, &layouts)?,
            xs::polygon_areas(hdf)?,
        )
    };
    let (geometry, authored_section_ids) = match expanded {
        Some(expanded) => expanded,
        None => read_geometry()?,
    };
    let read_seconds = started.elapsed().as_secs_f64();
    let junction_layouts =
        (text.is_some() && !geometry.junctions.is_empty()).then_some(layouts.as_slice());
    let computed = std::time::Instant::now();
    let mut tables = if mixed.is_some() {
        let tables = xs::tables_with_mesh(&geometry, junction_layouts)?;
        for table in tables
            .datasets
            .iter()
            .filter(|_| mixed != Some(MixedMode::Comparison))
        {
            if !table_matches(hdf, table)? {
                return Err(xs::Refused {
                    reasons: vec![format!(
                        "{}: generated cross-section table differs from native",
                        table.path
                    )],
                }
                .into());
            }
        }
        tables
    } else {
        xs::tables(&geometry, junction_layouts)?
    };
    let mut storage_ratings = Vec::with_capacity(storage_request.len());
    for (idx, request) in storage_request.into_iter().enumerate() {
        let family = request.hydraulics.compute().map_err(|error| xs::Refused {
            reasons: vec![format!("sa-connections: {}: {error:#}", request.name)],
        })?;
        let group = format!("{STRUCTURE_TABLES}/{}", request.name);
        tables.datasets.push(xs::Table {
            path: format!("{group}/Info"),
            shape: vec![family.info.len(), 2],
            values: xs::Values::I32(family.info.into_iter().flatten().collect()),
        });
        tables.datasets.push(xs::Table {
            path: format!("{group}/Values"),
            shape: vec![family.values.len(), 2],
            values: xs::Values::F32(family.values.into_iter().flatten().collect()),
        });
        storage_ratings.push(json!({
            "name": request.name,
            "edited": request.edited,
            "structure_node": request.structure_node,
            "curve_number": idx + 1,
        }));
    }
    let compute_seconds = computed.elapsed().as_secs_f64();
    ensure!(
        source_inputs == SourceInputs::capture(hdf)?,
        "authored 1D inputs changed while computing tables"
    );
    Ok(OneD {
        geometry_hdf: g_hdf.to_path_buf(),
        text_geometry: text_path.filter(|_| text.is_some()),
        power_body,
        authored_section_ids,
        junctions: geometry.junctions,
        inline_count: geometry.inline.len(),
        tables,
        topology,
        polygon_area,
        storage_ratings,
        read_seconds,
        compute_seconds,
        source_inputs,
    })
}
fn table_matches(
    hdf: &GeometryHdf,
    table: &ras_commander_fast_preprocess_xs::Table,
) -> Result<bool> {
    Ok(hdf.read_raw(&table.path)?.is_some_and(|(shape, raw)| {
        shape
            .iter()
            .copied()
            .eq(table.shape.iter().map(|n| *n as u64))
            && raw == table.values.le_bytes()
    }))
}

impl OneD {
    pub(crate) fn compare_mixed_replay(&self, hdf: &GeometryHdf) -> Result<Value> {
        use ras_commander_fast_preprocess_xs as xs;
        let mut statuses: BTreeMap<String, String> = xs::compare_topology(hdf, &self.topology)?
            .into_iter()
            .collect();
        if let Some(polygon) = &self.polygon_area {
            let only = xs::Topology {
                products: vec![polygon.clone()],
                ..Default::default()
            };
            statuses.extend(xs::compare_topology(hdf, &only)?);
        }
        for table in &self.tables.datasets {
            let status = if table_matches(hdf, table)? {
                "bitwise"
            } else {
                "different"
            };
            statuses.insert(table.path.clone(), status.into());
        }
        Ok(json!({
            "bitwise": statuses.values().all(|s| s == "bitwise"),
            "products": statuses,
        }))
    }

    /// Write the bundle (`manifest.json` plus one raw little-endian file per dataset) for
    /// `scripts/xs_tables/write_back.py`, and return a summary for reports.
    pub fn write(&self, out: &std::path::Path, qualification_replay: bool) -> Result<Value> {
        self.write_with_bridges(out, qualification_replay, &[])
    }

    pub fn write_with_bridges(
        &self,
        out: &std::path::Path,
        qualification_replay: bool,
        bridges: &[crate::qualified_bridges::QualifiedBridge],
    ) -> Result<Value> {
        std::fs::create_dir_all(out).with_context(|| format!("creating {}", out.display()))?;
        let mut entries = Vec::new();
        for table in &self.tables.datasets {
            let file = format!(
                "{}.bin",
                table
                    .path
                    .trim_start_matches("Geometry/")
                    .replace(['/', ' ', '\'', '\\'], "_")
            );
            std::fs::write(out.join(&file), table.values.le_bytes())
                .with_context(|| format!("writing {file}"))?;
            entries.push(json!({
                "dataset": table.path, "dtype": table.values.dtype(), "shape": table.shape, "file": file,
            }));
        }
        let mut extra = Vec::new();
        for product in self.topology.products.iter().chain(&self.polygon_area) {
            let file = format!(
                "{}.bin",
                product
                    .path
                    .trim_start_matches("Geometry/")
                    .replace(['/', ' ', '\'', '\\'], "_")
            );
            std::fs::write(out.join(&file), &product.bytes)
                .with_context(|| format!("writing {file}"))?;
            let mut entry = json!({
                "dataset": product.path, "dtype": product.element.dtype(), "shape": product.shape, "file": file,
            });
            if product.element == ras_commander_fast_preprocess_xs::Element::NodeAttributes {
                entry["fields"] = json!([
                    ["River", "|S16"],
                    ["Reach", "|S16"],
                    ["Station", "|S8"],
                    ["Name", "|S16"],
                    ["Type", "|S16"],
                    ["Snet Type", "<i4"]
                ]);
            }
            if matches!(
                product.element,
                ras_commander_fast_preprocess_xs::Element::Text(_)
                    | ras_commander_fast_preprocess_xs::Element::NodeAttributes
            ) {
                entry["string_padding"] = json!("space");
            }
            extra.push(entry);
        }
        let connectivity = json!({
            "groups": self.topology.groups.iter()
                .map(|g| format!("{}/{g}", ras_commander_fast_preprocess_xs::GEOM_PREPROCESS)).collect::<Vec<_>>(),
            "group_attributes": self.topology.attributes.iter()
                .map(|a| json!({"group": a.group, "name": a.name, "dtype": "<i4", "value": a.value}))
                .collect::<Vec<_>>(),
            "datasets": extra,
            "nodes": self.topology.nodes,
            "internal_boundaries": self.topology.internal_boundaries,
            "rows": self.topology.rows,
        });
        let mut manifest = json!({
            "kind": "ras-preprocess 1D cross-section tables",
            "connectivity": connectivity,
            "engine_version": env!("CARGO_PKG_VERSION"),
            "geometry_hdf": self.geometry_hdf.display().to_string(),
            "source_inputs": bridges.first().map_or(&self.source_inputs, |bridge| bridge.inputs()),
            "text_geometry": self.text_geometry.as_ref().map(|p| p.display().to_string()),
            "file_version": FILE_VERSION,
            "power_body": self.power_body.name(),
            "corrections": [],
            "section_count": self.tables.sections,
            "inline_count": self.inline_count,
            "storage_rating": if self.storage_ratings.len() == 1 {
                self.storage_ratings.first().cloned()
            } else {
                None
            },
            "storage_ratings": self.storage_ratings,
            "sections": self.authored_section_ids,
            "junctions": self.junctions,
            "slice_width": self.tables.slice_width,
            "timing_seconds": self.timing(),
            "datasets": entries,
        });
        if qualification_replay {
            manifest["qualification_replay"] = json!(true);
        }
        if bridges.len() == 1 {
            let entry = bridges[0].write_bundle(out, &self.topology, "bridge")?;
            manifest["bridge"] = entry.clone();
            manifest["bridges"] = json!([entry]);
        } else if !bridges.is_empty() {
            let mut entries = Vec::with_capacity(bridges.len());
            for (idx, bridge) in bridges.iter().enumerate() {
                entries.push(bridge.write_bundle(out, &self.topology, &format!("bridge-{idx}"))?);
            }
            manifest["bridges"] = json!(entries);
        }
        std::fs::write(
            out.join("manifest.json"),
            serde_json::to_string_pretty(&manifest)?,
        )?;
        eprintln!(
            "ras-preprocess: wrote {} 1D datasets for {} sections to {} (compute {:.3} s)",
            self.tables.datasets.len(),
            self.tables.sections,
            out.display(),
            self.compute_seconds
        );
        Ok(self.summary())
    }

    fn timing(&self) -> Value {
        json!({"read_geometry": self.read_seconds, "compute": self.compute_seconds})
    }

    /// The report record of the computed tables.
    pub fn summary(&self) -> Value {
        json!({
            "sections": self.tables.sections,
            "inline_structures": self.inline_count,
            "reach_cells": self.tables.get(&format!("{}/Cell Info", ras_commander_fast_preprocess_xs::PROPERTY_TABLES))
                .map_or(0, |t| t.shape[0]),
            "junctions": self.junctions.len(),
            "datasets": self.tables.datasets.len(),
            "connectivity_datasets": self.topology.products.len() + usize::from(self.polygon_area.is_some()),
            "nodes": self.topology.nodes,
            "internal_boundaries": self.topology.internal_boundaries,
            "solver_rows": self.topology.rows,
            "slice_width": self.tables.slice_width,
            "power_body": self.power_body.name(),
            "text_geometry": self.text_geometry.as_ref().map(|p| p.display().to_string()),
            "seconds": self.timing(),
        })
    }
}

fn section_features(section: &ras_commander_fast_preprocess_xs::Section) -> Vec<&'static str> {
    let mut features = Vec::new();
    if section.levees.iter().any(Option::is_some) {
        features.push("levee");
    }
    if section.ineffective.iter().any(|block| !block.permanent) {
        features.push("nonpermanent ineffective block");
    }
    if section.ineffective.iter().any(|block| block.permanent) {
        features.push("permanent ineffective block");
    }
    if !section.obstructions.is_empty() {
        features.push("blocked obstruction");
    }
    let [left, right] = section.banks;
    let first = section.points.first().map_or(left, |point| point[0]);
    let last = section.points.last().map_or(right, |point| point[0]);
    if section.manning.iter().any(|&[station, _]| {
        first < station && station < last && station != left && station != right
    }) {
        features.push("Manning breakpoint inside a bank zone");
    }
    if section
        .points
        .windows(2)
        .any(|pair| pair[0][0] == pair[1][0] && pair[0][1] != pair[1][1])
    {
        features.push("vertical profile segment");
    }
    features
}

fn compare_flow_distribution(
    hdf: &GeometryHdf,
    sections: &[ras_commander_fast_preprocess_xs::Section],
    products: &mut BTreeMap<String, Value>,
) -> Result<()> {
    let file = hdf.file();
    if file.group(FLOW_DISTRIBUTION).is_err() {
        return Ok(());
    }
    let info_key = format!("{FLOW_DISTRIBUTION}/Info");
    let stations_key = format!("{FLOW_DISTRIBUTION}/Stations");
    let water_key = format!("{FLOW_DISTRIBUTION}/Water Surface");
    let info_ds = file.dataset(&info_key)?;
    let stations_ds = file.dataset(&stations_key)?;
    let water_ds = file.dataset(&water_key)?;
    ensure!(
        info_ds.shape() == [sections.len() as u64, 3],
        "expected three flow-distribution Info values per section"
    );
    let &[station_rows, station_width] = stations_ds.shape() else {
        anyhow::bail!("expected a two-dimensional flow-distribution Stations dataset");
    };
    ensure!(
        station_rows == sections.len() as u64 && station_width > 0,
        "expected one flow-distribution Stations row per section"
    );
    ensure!(
        matches!(water_ds.shape(), [_, 3]),
        "expected three Water Surface columns"
    );
    let info = info_ds.read_array::<i32>()?.into_raw_vec_and_offset().0;
    let stations = stations_ds.read_array::<f32>()?.into_raw_vec_and_offset().0;
    let water = water_ds.read_array::<f32>()?.into_raw_vec_and_offset().0;
    let station_width = usize::try_from(station_width)?;
    let mut slice_data = Vec::new();
    for name in SLICE_DATASETS {
        let key = format!("{FLOW_DISTRIBUTION}/{name}");
        let ds = file.dataset(&key)?;
        let &[rows, width] = ds.shape() else {
            anyhow::bail!("expected a two-dimensional {name} dataset");
        };
        ensure!(
            rows == (water.len() / 3) as u64,
            "{name} rows differ from Water Surface rows"
        );
        let values = ds.read_array::<f32>()?.into_raw_vec_and_offset().0;
        slice_data.push((key, usize::try_from(width)?, values, Bits::default()));
    }
    let mut info_stats = [Bits::default(), Bits::default(), Bits::default()];
    let mut station_stats = Bits::default();
    let mut water_stats = Bits::default();
    let mut refusals: BTreeMap<String, usize> = BTreeMap::new();
    let mut offset = Some(0i32);
    let mut complete_water_coverage = true;
    let debug_diffs = std::env::var_os("XS_DUMP_DIFFS").is_some();
    for ((section, record), native_stations) in sections
        .iter()
        .zip(info.chunks_exact(3))
        .zip(stations.chunks_exact(station_width))
    {
        if let Ok(boundaries) =
            ras_commander_fast_preprocess_xs::flow_distribution_stations(section)
        {
            info_stats[2].integer(i32::try_from(boundaries.len() - 1)?, record[2]);
            if boundaries.len() <= station_width {
                // The padding width is taken from the oracle's shape.
                let padded = boundaries.into_iter().chain(std::iter::repeat(0.0));
                for (actual, &expected) in padded.zip(native_stations) {
                    station_stats.float(actual, expected);
                }
            }
        }
        let Ok(grid) = ras_commander_fast_preprocess_xs::flow_grid(section) else {
            offset = None;
            complete_water_coverage = false;
            continue;
        };
        let count = i32::try_from(grid.len() - 1)?;
        if let Some(start) = offset {
            info_stats[0].integer(start, record[0]);
            offset = Some(
                start
                    .checked_add(count)
                    .context("flow-distribution index overflows")?,
            );
        }
        info_stats[1].integer(count, record[1]);
        let start = usize::try_from(record[0])?;
        let end = start
            .checked_add(usize::try_from(record[1])?)
            .context("flow-distribution range overflows")?;
        ensure!(
            end <= water.len() / 3,
            "flow-distribution Info points outside Water Surface"
        );
        let native = water[start * 3..end * 3].chunks_exact(3);
        complete_water_coverage &= native.len() == usize::try_from(count)?;
        let slice_rows = ras_commander_fast_preprocess_xs::SliceEvaluator::new(section)
            .and_then(|evaluator| evaluator.rows(&grid[1..]));
        let slice_rows = match slice_rows {
            Ok(rows) => Some(rows),
            Err(error) => {
                *refusals
                    .entry(
                        format!("{error:#}")
                            .trim_start_matches(&format!("{}: ", section.id))
                            .to_owned(),
                    )
                    .or_default() += 1;
                None
            }
        };
        for (row_index, (actual, expected)) in grid.into_iter().skip(1).zip(native).enumerate() {
            let Some(row) = slice_rows.as_ref().map(|rows| &rows[row_index]) else {
                water_stats.float(actual, expected[0]);
                continue;
            };
            for (a, b) in row.water_surface.iter().zip(expected) {
                water_stats.float(*a, *b);
            }
            let outputs = [
                &row.area,
                &row.conveyance,
                &row.velocity_factor,
                &row.shear_factor,
                &row.top_width,
                &row.wetted_perimeter,
            ];
            for ((key, width, values, stats), output) in slice_data.iter_mut().zip(outputs) {
                let native_row = &values[(start + row_index) * *width..][..*width];
                let padded = output.iter().copied().chain(std::iter::repeat(0.0));
                for (slice, (a, &b)) in padded.zip(native_row).enumerate() {
                    if debug_diffs && a.to_bits() != b.to_bits() {
                        eprintln!(
                            "DIFF {} {} row {row_index} ws {} slice {slice} rust {a:e} native {b:e}",
                            key.rsplit('/').next().unwrap_or_default(),
                            section.id,
                            row.water_surface[0]
                        );
                    }
                    stats.float(a, b);
                }
            }
        }
    }
    if complete_water_coverage
        && !water.is_empty()
        && offset == Some(i32::try_from(water.len() / 3 - 1)?)
    {
        // Native appends one all-zero row outside all packed section ranges.
        for value in &water[water.len() - 3..] {
            water_stats.float(0.0, *value);
        }
        for (_, width, values, stats) in &mut slice_data {
            for value in &values[values.len() - *width..] {
                stats.float(0.0, *value);
            }
        }
    }
    for (key, _, values, stats) in slice_data {
        let mut value = stats_value(values.len(), stats);
        value["refused_sections"] = json!(refusals);
        products.insert(key, value);
    }
    let mut index = stats_value(
        info.len(),
        info_stats.iter().fold(Bits::default(), Bits::merge),
    );
    index["columns"] = json!(info_stats);
    products.insert(info_key, index);
    let mut stations = stats_value(stations.len(), station_stats);
    stations["layout"] = json!("station padding width supplied by the native dataset");
    products.insert(stations_key, stations);
    let mut water = stats_value(water.len(), water_stats);
    water["refused_sections"] = json!(refusals);
    products.insert(water_key, water);
    Ok(())
}

fn compare_cells(
    hdf: &GeometryHdf,
    geometry: &ras_commander_fast_preprocess_xs::Geometry,
    products: &mut BTreeMap<String, Value>,
) -> Result<()> {
    let file = hdf.file();
    let info_key = format!("{PROPERTY_TABLES}/Cell Info");
    let value_key = format!("{PROPERTY_TABLES}/Cell Value");
    let info = file.dataset(&info_key)?;
    let values = file.dataset(&value_key)?;
    ensure!(
        matches!(info.shape(), [_, 2]),
        "native Cell Info does not have 2 columns"
    );
    ensure!(
        matches!(values.shape(), [_, 3]),
        "native Cell Value does not have 3 columns"
    );
    let info = info.read_array::<i32>()?.into_raw_vec_and_offset().0;
    let values = values.read_array::<f32>()?.into_raw_vec_and_offset().0;
    let mut info_stats: [Bits; 2] = Default::default();
    let mut columns: [Bits; 3] = Default::default();
    // In `Cell Info` order, split at inline structures.
    let cells = ras_commander_fast_preprocess_xs::reach_cell_pairs(geometry);
    let mut offset = Some(0i32);
    if geometry
        .unsupported
        .contains(&"units other than US Customary")
    {
        return Ok(());
    }
    if cells.len() != info.len() / 2 {
        products.insert(
            info_key,
            json!({"status": "unimplemented", "native_elements": info.len(),
            "reason": "reach ordering or structure connectivity changes the native cell count"}),
        );
        return Ok(());
    }
    for (pair, record) in cells.iter().zip(info.chunks_exact(2)) {
        let start = usize::try_from(record[0])?
            .checked_mul(3)
            .context("Cell Value offset overflows")?;
        let count = usize::try_from(record[1])?;
        let end = count
            .checked_mul(3)
            .and_then(|n| start.checked_add(n))
            .context("Cell Value range overflows")?;
        let expected = values
            .get(start..end)
            .context("Cell Info points outside Cell Value")?;
        let Ok(rows) = ras_commander_fast_preprocess_xs::cell_pair_rows(pair) else {
            offset = None;
            continue;
        };
        let rows_count = i32::try_from(rows.len())?;
        info_stats[1].integer(rows_count, record[1]);
        if let Some(start) = offset {
            info_stats[0].integer(start, record[0]);
            offset = start.checked_add(rows_count);
        }
        for (actual, expected) in rows.iter().zip(expected.chunks_exact(3)) {
            for (column, (&a, &b)) in actual.iter().zip(expected).enumerate() {
                columns[column].float(a, b);
            }
        }
    }
    let mut info = stats_value(
        info.len(),
        info_stats.iter().fold(Bits::default(), Bits::merge),
    );
    info["columns"] = json!(info_stats);
    if info["status"] != "bitwise" {
        info["reason"] = json!("reach-cell indexes require native preprocessing");
    }
    products.insert(info_key, info);
    let mut value = stats_value(
        values.len(),
        columns.iter().fold(Bits::default(), Bits::merge),
    );
    value["columns"] = json!(columns);
    if value["status"] != "bitwise" {
        value["reason"] = json!("reach-cell volume and surface area require native preprocessing");
    }
    products.insert(value_key, value);
    Ok(())
}

fn compare_storage_properties(
    hdf: &GeometryHdf,
    sections: &[ras_commander_fast_preprocess_xs::Section],
    products: &mut BTreeMap<String, Value>,
) -> Result<()> {
    let computed: Vec<_> = sections
        .iter()
        .map(
            |section| match ras_commander_fast_preprocess_xs::storage_properties(section) {
                Some([elv, store]) => [Some(elv), Some(store)],
                None => [
                    None,
                    ras_commander_fast_preprocess_xs::overbank_storage_elevation(section),
                ],
            },
        )
        .collect();
    for (column, name) in ["ELV", "Z_OB_Store"].into_iter().enumerate() {
        let key = format!("{XSEC_PROPERTIES}/{name}");
        let ds = hdf.file().dataset(&key)?;
        ensure!(
            ds.shape() == [sections.len() as u64],
            "unexpected native {name} shape: {:?}",
            ds.shape()
        );
        let values = ds.read_array::<f32>()?;
        let mut stats = Bits::default();
        for (actual, &expected) in computed.iter().zip(values.iter()) {
            if let Some(actual) = actual[column] {
                stats.float(actual, expected);
            }
        }
        products.insert(key, stats_value(values.len(), stats));
    }
    Ok(())
}

fn compare_junction_cells(
    hdf: &GeometryHdf,
    geometry: &ras_commander_fast_preprocess_xs::Geometry,
    text_geometry: Option<&std::path::Path>,
    products: &mut BTreeMap<String, Value>,
) -> Result<()> {
    let file = hdf.file();
    let info_key = format!("{PROPERTY_TABLES}/Junction Cell Info");
    let value_key = format!("{PROPERTY_TABLES}/Junction Cell Value");
    let (Ok(info), Ok(values)) = (file.dataset(&info_key), file.dataset(&value_key)) else {
        return Ok(());
    };
    let Some(text) = text_geometry.and_then(|path| std::fs::read_to_string(path).ok()) else {
        return Ok(());
    };
    ensure!(
        matches!(info.shape(), [_, 2]) && matches!(values.shape(), [_, 3]),
        "unexpected native junction-cell layout"
    );
    let info = info.read_array::<i32>()?.into_raw_vec_and_offset().0;
    let values = values.read_array::<f32>()?.into_raw_vec_and_offset().0;
    let layouts = ras_commander_fast_preprocess_xs::junction_layouts(&text)?;
    let mut info_stats: [Bits; 2] = Default::default();
    let mut columns: [Bits; 3] = Default::default();
    let mut offset = Some(0i32);
    let mut refused = Vec::new();
    for (name, record) in geometry.junctions.iter().zip(info.chunks_exact(2)) {
        let Some(layout) = layouts.iter().find(|layout| &layout.name == name) else {
            refused.push(format!("{name}: junction missing from the text geometry"));
            offset = None;
            continue;
        };
        let rows = match ras_commander_fast_preprocess_xs::junction_cell_rows(geometry, layout) {
            Ok(rows) => rows,
            Err(error) => {
                refused.push(format!("{name}: {error:#}"));
                offset = None;
                continue;
            }
        };
        let count = i32::try_from(rows.len())?;
        info_stats[1].integer(count, record[1]);
        if let Some(start) = offset {
            info_stats[0].integer(start, record[0]);
            offset = start.checked_add(count);
        }
        let start = usize::try_from(record[0])? * 3;
        let end = start + usize::try_from(record[1])? * 3;
        let expected = values
            .get(start..end)
            .context("Junction Cell Info points outside Junction Cell Value")?;
        for (actual, expected) in rows.iter().zip(expected.chunks_exact(3)) {
            for (column, (&a, &b)) in actual.iter().zip(expected).enumerate() {
                columns[column].float(a, b);
            }
        }
    }
    let mut info_value = stats_value(
        info.len(),
        info_stats.iter().fold(Bits::default(), Bits::merge),
    );
    info_value["columns"] = json!(info_stats);
    info_value["refused"] = json!(refused);
    products.insert(info_key, info_value);
    let mut value = stats_value(
        values.len(),
        columns.iter().fold(Bits::default(), Bits::merge),
    );
    value["columns"] = json!(columns);
    products.insert(value_key, value);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_d_bundle_records_qualification_replay_only_when_requested() -> Result<()> {
        use ras_commander_fast_preprocess_stage4::h5write::{Attr, File, encode};
        use ras_commander_fast_preprocess_xs::{Tables, Topology};

        let dir = tempfile::tempdir()?;
        let geometry_hdf = dir.path().join("synthetic.g01.hdf");
        let geometry = File {
            attrs: vec![Attr::text("Units System", "US Customary")],
            datasets: Vec::new(),
            group_attrs: Vec::new(),
        };
        std::fs::write(&geometry_hdf, encode(&geometry))?;
        let source_inputs = SourceInputs::capture(&GeometryHdf::open(&geometry_hdf)?)?;
        let one_d = OneD {
            geometry_hdf,
            text_geometry: None,
            power_body: ras_commander_fast_preprocess_xs::PowerBody::L9,
            authored_section_ids: Vec::new(),
            junctions: Vec::new(),
            inline_count: 0,
            tables: Tables {
                sections: 0,
                slice_width: 0,
                datasets: Vec::new(),
            },
            topology: Topology::default(),
            polygon_area: None,
            storage_ratings: Vec::new(),
            read_seconds: 0.0,
            compute_seconds: 0.0,
            source_inputs,
        };

        let ordinary = dir.path().join("ordinary").join("1d");
        one_d.write(&ordinary, false)?;
        let replay = dir.path().join("replay").join("1d");
        one_d.write(&replay, true)?;
        let ordinary: Value =
            serde_json::from_slice(&std::fs::read(ordinary.join("manifest.json"))?)?;
        let mut replay: Value =
            serde_json::from_slice(&std::fs::read(replay.join("manifest.json"))?)?;
        assert_eq!(
            replay
                .as_object_mut()
                .unwrap()
                .remove("qualification_replay"),
            Some(json!(true))
        );
        assert_eq!(replay, ordinary);
        Ok(())
    }

    #[test]
    fn xsec_value_requires_exact_row_counts_even_when_the_overlap_matches() {
        let mut columns: [Bits; VALUE_COLUMNS] = Default::default();
        for col in &mut columns {
            col.float(1.0, 1.0);
        }
        assert_eq!(
            xsec_value_stats(VALUE_COLUMNS, &columns, 0)["status"],
            "bitwise"
        );
        let extra_row = xsec_value_stats(VALUE_COLUMNS, &columns, 1);
        assert_eq!(extra_row["status"], "different");
        assert_eq!(extra_row["row_count_mismatches"], 1);
    }

    #[test]
    fn xs_version_gate_keeps_701_comparison_read_only() {
        let v701 = Some("HEC-RAS 7.0.1 June 2026");
        let v702 = Some(FILE_VERSION);
        assert!(check_file_version(v701, false).is_ok());
        assert!(check_file_version(v701, true).is_err());
        assert!(check_file_version(v702, false).is_ok());
        assert!(check_file_version(v702, true).is_ok());
        for other in [None, Some("HEC-RAS 6.6 September 2024")] {
            assert!(check_file_version(other, false).is_err());
            assert!(check_file_version(other, true).is_err());
        }
    }
}

#[cfg(test)]
mod inline_tests {
    use super::*;

    #[test]
    fn inline_weir_or_gates_require_no_rating_family() {
        let mut row = BTreeMap::from([
            ("Mode".into(), AttrValue::Text(" ".into())),
            ("Culvert Groups".into(), AttrValue::I64(0)),
            ("Use RC Family".into(), AttrValue::U64(0)),
            ("Use Override HTabIBCurves".into(), AttrValue::U64(0)),
            ("HTAB RC Count".into(), AttrValue::I64(0)),
        ]);
        for gates in [0, 3] {
            for culverts in [0, 2] {
                row.insert("Gate Groups".into(), AttrValue::I64(gates));
                row.insert("Culvert Groups".into(), AttrValue::I64(culverts));
                assert_eq!(inline_form_refusal(&row), None);
            }
        }
        row.insert("Culvert Groups".into(), AttrValue::I64(0));
        for field in [
            "Use RC Family",
            "Use Override HTabIBCurves",
            "HTAB RC Count",
        ] {
            let original = row.insert(field.into(), AttrValue::I64(1)).unwrap();
            assert_eq!(inline_form_refusal(&row), Some(field));
            row.remove(field);
            assert_eq!(inline_form_refusal(&row), Some(field));
            row.insert(field.into(), original);
        }
        row.insert("Mode".into(), AttrValue::Text("Other".into()));
        assert!(inline_form_refusal(&row).is_some());
    }
}
