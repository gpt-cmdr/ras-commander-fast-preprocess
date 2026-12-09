//! `inspect`: JSON summary of a geometry HDF.

use std::path::Path;
use std::time::Instant;

use anyhow::Result;
use ras_commander_fast_preprocess_hdf::features::{Component, FeatureCount};
use ras_commander_fast_preprocess_hdf::{
    Area2D, GeometryHdf, PackedTable, read_terrain_sources, resolve_terrain_hdf,
};
use ras_commander_fast_preprocess_terrain::TerrainRaster;
use ras_commander_fast_preprocess_xs::Refused;
use serde::Serialize;
use serde_json::{Value, json};

pub fn run(
    g_hdf: &Path,
    area: Option<&str>,
    samples: usize,
    terrain: bool,
    plan: Option<&Path>,
    common: &crate::Common,
) -> Result<Value> {
    let t0 = Instant::now();
    let g = GeometryHdf::open(g_hdf)?;
    let version = crate::version::check(&g, common.require_supported_version)?;
    let plan_refusal = match crate::scope::enforce_1d_plan_geometry(&g, plan, "inspect") {
        Ok(_) => None,
        Err(error) => Some(error.downcast::<crate::scope::Refused>()?),
    };
    // Refusals are reported by inspect without failing the command.
    let scope = crate::scope::Scope::for_inspect(&g, &common.allow_unqualified)?;
    let root = g.root_attributes()?;
    let records = g.flow_area_records()?;
    // A geometry without 2D flow areas (a 1D model) is summarised too: its components are the
    // point of inspecting it.
    let names = if ras_commander_fast_preprocess_hdf::features::has_flow_areas(&g) {
        g.area_names()?
    } else {
        Vec::new()
    };
    let selected: Vec<String> = match area {
        Some(a) => vec![a.to_string()],
        None => names.clone(),
    };
    let mut areas = Vec::new();
    for name in &selected {
        let t = Instant::now();
        let a = g.read_area(Some(name))?;
        let read_ms = t.elapsed().as_secs_f64() * 1e3;
        let mut v = area_summary(&a, samples);
        v["read_ms"] = json!(read_ms);
        if terrain {
            v["terrain"] = terrain_summary(g_hdf, &a);
        }
        areas.push(v);
    }
    let mut out = json!({
        "file": g_hdf.display().to_string(),
        "root": root,
        "units_us_customary": root.is_us_customary(),
        "flow_area_records": records,
        "area_names": names,
        "areas": areas,
        "total_ms": t0.elapsed().as_secs_f64() * 1e3,
    });
    version.record(&mut out);
    scope.record(g_hdf, &mut out);
    if scope.mixed_river
        && let Err(error) = crate::xs_htab::verify_mixed_structure_scope(&g)
            .and_then(|()| crate::all::verified_mixed_weir(&g))
    {
        out["refused"] = json!({
            "reason": "mixed-river-refused",
            "message": format!("refused: {}: {error:#} (nothing was written)", g_hdf.display()),
        });
    }
    if scope.one_d_qualified()
        && let Some(feature) = scope
            .features
            .features
            .iter()
            .find(|feature| feature.component == Component::InlineStructures)
    {
        let rows = crate::xs_htab::structure_rows(&g)?;
        let reasons = crate::xs_htab::inline_refusals(&g, feature.count, &rows)?;
        record_inline_refusals(g_hdf, &mut out, feature, reasons);
    }
    if let Some(plan) = plan_refusal {
        let refusal = &mut out["refused"];
        if refusal.is_null() {
            *refusal = plan.report["refused"].clone();
        } else {
            let message = refusal["message"].as_str().unwrap_or_default();
            refusal["message"] = json!(format!("{message}. {}", plan.message));
            let mut items = refusal["items"].as_array().cloned().unwrap_or_default();
            if let Some(plan_items) = plan.report["refused"]["items"].as_array() {
                items.extend_from_slice(plan_items);
            }
            refusal["items"] = json!(items);
        }
    }
    Ok(out)
}

fn record_inline_refusals(
    g_hdf: &Path,
    report: &mut Value,
    feature: &FeatureCount,
    reasons: Vec<String>,
) {
    if reasons.is_empty() {
        return;
    }
    let detail = Refused { reasons };
    let refusal = &mut report["refused"];
    if refusal.is_null() {
        *refusal = json!({
            "reason": "1d-tables-refused",
            "message": format!("refused: {}: {detail} (nothing was written)", g_hdf.display()),
            "items": detail.reasons,
            "components": [feature],
        });
        return;
    }

    let message = refusal["message"].as_str().unwrap_or_default();
    refusal["message"] = json!(format!("{message}. {detail}"));
    let mut items = refusal["items"].as_array().cloned().unwrap_or_default();
    items.extend(detail.reasons.into_iter().map(Value::String));
    refusal["items"] = json!(items);
    if let Some(components) = refusal["components"].as_array_mut()
        && !components.iter().any(|c| c["id"] == feature.id)
    {
        components.push(json!(feature));
    }
}

fn head<T: Serialize + Clone>(v: &[T], n: usize) -> Value {
    json!(v.iter().take(n).cloned().collect::<Vec<_>>())
}

fn packed<T: Serialize + Clone, const N: usize>(t: Option<&PackedTable<T, N>>, n: usize) -> Value
where
    [T; N]: Serialize,
{
    match t {
        None => Value::Null,
        Some(t) => json!({
            "info_path": t.info_path,
            "values_path": t.values_path,
            "value_columns": t.value_columns,
            "value_units": t.value_units,
            "stats": t.stats(),
            "info_head": head(&t.info, n),
            "row0": t.row(0).map(|r| head(r, n)),
        }),
    }
}

fn area_summary(a: &Area2D, n: usize) -> Value {
    json!({
        "name": a.name,
        "group_path": a.group_path,
        "counts": a.counts(),
        "tolerances": a.tolerances(),
        "attributes": a.attributes,
        "record": a.record,
        "packed": {
            "cells_face_and_orientation": packed(Some(&a.cells_face_and_orientation), n),
            "faces_perimeter": packed(a.faces_perimeter.as_ref(), n),
            "faces_profile": packed(a.faces_profile.as_ref(), n),
            "faces_area_elevation": packed(a.faces_area_elevation.as_ref(), n),
            "cells_volume_elevation": packed(a.cells_volume_elevation.as_ref(), n),
        },
        "samples": {
            "cells_center_coordinate": head(&a.cells_center_coordinate, n),
            "faces_facepoint_indexes": head(&a.faces_facepoint_indexes, n),
            "facepoints_coordinate": head(&a.facepoints_coordinate, n),
            "faces_minimum_elevation": a.faces_minimum_elevation.as_deref().map(|v| head(v, n)),
            "faces_low_elevation_centroid": a.faces_low_elevation_centroid.as_deref().map(|v| head(v, n)),
            "cells_surface_area": a.cells_surface_area.as_deref().map(|v| head(v, n)),
            "cells_minimum_elevation": a.cells_minimum_elevation.as_deref().map(|v| head(v, n)),
            "cells_center_mannings_n": a.cells_center_mannings_n.as_deref().map(|v| head(v, n)),
        },
        "other_mannings_n": a.other_mannings_n.iter().map(|(k, v)| json!({"name": k, "len": v.len(), "head": head(v, n)})).collect::<Vec<_>>(),
        "datasets": a.datasets,
    })
}

fn terrain_summary(g_hdf: &Path, a: &Area2D) -> Value {
    let Some(filename) = a.attributes.terrain_filename.as_deref() else {
        return json!({"error": "area has no `Terrain Filename` attribute"});
    };
    let result = (|| -> Result<Value> {
        let terrain_hdf = resolve_terrain_hdf(g_hdf, filename)?;
        let sources = read_terrain_sources(&terrain_hdf)?;
        let mut raster_info = Value::Null;
        if let Some(first) = sources.first() {
            let t = Instant::now();
            let mut r = TerrainRaster::open(&first.path)?;
            let (w, h) = (r.width().min(64), r.height().min(64));
            let (x, y) = ((r.width() - w) / 2, (r.height() - h) / 2);
            let win = r.read_window_f32(x, y, w, h)?;
            let valid: Vec<f32> = win.values.iter().copied().filter(|v| !v.is_nan()).collect();
            raster_info = json!({
                "path": first.path.display().to_string(),
                "width": r.width(),
                "height": r.height(),
                "band_count": r.band_count(),
                "geo_transform": r.geo_transform(),
                "nodata": r.nodata(),
                "block_size": r.block_size(),
                "sample_window": {
                    "x": x, "y": y, "width": w, "height": h,
                    "valid": valid.len(),
                    "min": valid.iter().copied().reduce(f32::min),
                    "max": valid.iter().copied().reduce(f32::max),
                },
                "open_and_read_ms": t.elapsed().as_secs_f64() * 1e3,
            });
        }
        Ok(json!({
            "terrain_filename": filename,
            "terrain_hdf": terrain_hdf.display().to_string(),
            "sources": sources,
            "raster": raster_info,
        }))
    })();
    result.unwrap_or_else(|e| json!({"terrain_filename": filename, "error": format!("{e:#}")}))
}

#[cfg(test)]
mod tests {
    use super::*;
    use ras_commander_fast_preprocess_hdf::features::Source;

    #[test]
    fn reports_unsupported_inline_row_with_its_compute_reason() {
        let component = Component::InlineStructures;
        let feature = FeatureCount {
            id: component.id(),
            component,
            label: component.label(),
            count: 1,
            source: Source::Hdf,
            location: component.hdf_location(),
            types: Vec::new(),
        };
        let reason = "inline-structures: River, Reach (30): Culvert Groups";
        let path = Path::new("Synthetic.g01.hdf");
        let mut report = json!({"refused": null});
        record_inline_refusals(path, &mut report, &feature, vec![reason.into()]);
        assert_eq!(report["refused"]["reason"], "1d-tables-refused");
        assert_eq!(report["refused"]["items"], json!([reason]));
        assert_eq!(report["refused"]["components"][0]["id"], component.id());
        assert!(
            report["refused"]["message"]
                .as_str()
                .unwrap()
                .contains(reason)
        );
    }
}
