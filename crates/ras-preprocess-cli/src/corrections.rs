//! Opt-in departures from default HEC-RAS behaviour.
//!
//! W-1, D-2, D-4, D-7 and D-8 are corrections. D-5 is a network-share approximation.
//!
//! | Flag | Defect | Subcommands |
//! |---|---|---|
//! | `--correct-rotated-ellipse-crossings` | W-1, rotated-ellipse face crossings (Stage 1) | `stage1`, `all` |
//! | `--correct-composite-mask` | D-4, Composite LC cell mask never cleared (Stage 2) | `all` |
//! | `--hecras-network-share-mfn-drop` | D-5, approximate the network-share loss of MFN base overrides (Stage 2) | `all` |
//! | `--correct-green-ampt-optional` | D-2, Green-Ampt optional variables treated as mandatory (Stage 2) | `all` |
//! | `--correct-split-spokes` | D-7, spurious flagged spokes when a containment TIN splits a flagged edge (Stage 2) | `all` |
//! | `--correct-tiff-tile-drop` | D-8, Composite LC query loses the last GeoTIFF tile column or row (Stage 2) | `all` |
//!
//! When a flag is on, the run records it:
//! - one line on stderr per requested correction (always, saying whether it changed anything);
//! - `corrections` in the JSON report and in `manifest.json`: always present, `[]` when no
//!   correction changed anything, otherwise one `{"id", "name",...}` entry per correction that
//!   did, with the `layers` (W-1) or 2D `areas` (D-4, D-5) it changed;
//! - the root attribute [`ras_commander_fast_preprocess_stage4::stage1_eval::CORRECTIONS_ATTRIBUTE`] of a
//!   written HDF file (`stage1 --out`, and `scripts/hdf_writeback.py` from an `all --out`
//!   manifest), **only when a correction changed something**, so a file without it is
//!   written with the default rules or opt-ins that did not change the result.
//!
//! "Changed something": W-1, a face's contained intervals splice differently from native's;
//! D-4 and D-5, the area's Stage 2 products (cell n, family parameters and classifications,
//! face n and MFN profiles) differ bitwise from the default rule's. For D-4 and D-5 the default
//! rule is computed a second time when the corresponding flag is on. D-7 and D-8: the corrected
//! rule departed from native's in the area's Stage 2 (D-7, a containment-TIN flag lookup that
//! native answers with edge 2; D-8, a Composite LC query pixel in a GeoTIFF tile native drops).
//! The tables then usually, but not necessarily, differ.

use ras_commander_fast_preprocess_stage4::mods::EllipseCrossingRule;
use ras_commander_fast_preprocess_stage4::terrain::TerrainOptions;
use serde_json::{Value, json};

/// Defect id of W-1 (`docs/native-defects.md`).
pub const ROTATED_ELLIPSE_ID: &str = "hecras-rotated-ellipse-face-crossings";
/// Human name of W-1.
pub const ROTATED_ELLIPSE_NAME: &str = "rotated-ellipse face crossings";
/// Defect id of D-4.
pub const COMPOSITE_MASK_ID: &str = "hecras-composite-mask-stale";
/// Human name of D-4.
pub const COMPOSITE_MASK_NAME: &str = "Composite LC cell mask";
/// Defect id of D-5.
pub const FACE_MANN_ID: &str = "hecras-network-share-face-mann-drop";
/// Human name of D-5.
pub const FACE_MANN_NAME: &str = "Network-share Multiple Face Mann n override drop";

/// Defect id of D-2.
pub const GREEN_AMPT_ID: &str = "hecras-green-ampt-optional-mandatory";
/// Human name of D-2.
pub const GREEN_AMPT_NAME: &str = "Green-Ampt optional variables";

/// Defect id of D-7.
pub const SPLIT_SPOKES_ID: &str = "hecras-tin-split-spokes";
/// Human name of D-7.
pub const SPLIT_SPOKES_NAME: &str = "containment TIN flagged-edge split spokes";
/// Defect id of D-8.
pub const TIFF_TILE_ID: &str = "hecras-tiff-tile-drop";
/// Human name of D-8.
pub const TIFF_TILE_NAME: &str = "Composite LC GeoTIFF tile drop";

/// One correction: whether it was requested and what it changed.
#[derive(Debug, Default)]
struct One {
    requested: bool,
    /// Layers (W-1) or 2D areas (D-4, D-5) it changed, first seen first.
    changed: Vec<String>,
}

impl One {
    fn add<'a>(&mut self, items: impl IntoIterator<Item = &'a String>) {
        for l in items {
            if !self.changed.contains(l) {
                self.changed.push(l.clone());
            }
        }
    }
}

/// The corrections requested for a run and what they changed.
#[derive(Debug, Default)]
pub struct Corrections {
    rotated_ellipse: One,
    composite_mask: One,
    face_mann: One,
    green_ampt: One,
    split_spokes: One,
    tiff_tiles: One,
}

/// `(id, name, key of the changed items)` per correction, in report order.
const TABLE: [(&str, &str, &str); 6] = [
    (ROTATED_ELLIPSE_ID, ROTATED_ELLIPSE_NAME, "layers"),
    (COMPOSITE_MASK_ID, COMPOSITE_MASK_NAME, "areas"),
    (FACE_MANN_ID, FACE_MANN_NAME, "areas"),
    (GREEN_AMPT_ID, GREEN_AMPT_NAME, "areas"),
    (SPLIT_SPOKES_ID, SPLIT_SPOKES_NAME, "areas"),
    (TIFF_TILE_ID, TIFF_TILE_NAME, "areas"),
];

impl Corrections {
    /// Only the Stage 1 correction (the `stage1` subcommand).
    pub fn new(rotated_ellipse: bool) -> Self {
        Self::with_stage2(rotated_ellipse, false, false)
    }

    pub fn with_stage2(rotated_ellipse: bool, composite_mask: bool, face_mann: bool) -> Self {
        let one = |requested| One {
            requested,
            changed: Vec::new(),
        };
        Self {
            rotated_ellipse: one(rotated_ellipse),
            composite_mask: one(composite_mask),
            face_mann: one(face_mann),
            green_ampt: one(false),
            split_spokes: one(false),
            tiff_tiles: one(false),
        }
    }

    /// Request the D-2 correction.
    pub fn request_green_ampt(&mut self, requested: bool) {
        self.green_ampt.requested = requested;
    }

    /// Record that D-2's correction changed `area` (native would have failed there).
    pub fn add_green_ampt_area(&mut self, area: &str) {
        self.green_ampt.add([&area.to_string()]);
    }

    /// Request the D-7 correction.
    pub fn request_split_spokes(&mut self, requested: bool) {
        self.split_spokes.requested = requested;
    }

    /// Record that D-7's corrected rule departed from native's in `area`.
    pub fn add_split_spokes_area(&mut self, area: &str) {
        self.split_spokes.add([&area.to_string()]);
    }

    /// Request the D-8 correction.
    pub fn request_tiff_tiles(&mut self, requested: bool) {
        self.tiff_tiles.requested = requested;
    }

    /// Record that D-8's corrected rule read pixels native drops in `area`.
    pub fn add_tiff_tiles_area(&mut self, area: &str) {
        self.tiff_tiles.add([&area.to_string()]);
    }

    fn all(&self) -> [&One; 6] {
        [
            &self.rotated_ellipse,
            &self.composite_mask,
            &self.face_mann,
            &self.green_ampt,
            &self.split_spokes,
            &self.tiff_tiles,
        ]
    }

    /// The Stage 1 rule for rotated ellipses.
    pub fn ellipse_rule(&self) -> EllipseCrossingRule {
        if self.rotated_ellipse.requested {
            EllipseCrossingRule::Corrected
        } else {
            EllipseCrossingRule::Native
        }
    }

    /// Terrain open options carrying the Stage 1 rules (environment overrides included).
    pub fn terrain_options(&self, cache_bytes: u64) -> TerrainOptions {
        let mut o = TerrainOptions::from_env(cache_bytes);
        o.ellipse_crossings = self.ellipse_rule();
        o
    }

    /// Record one area's Stage 1 `corrected_layers` (W-1).
    pub fn add_layers<'a>(&mut self, layers: impl IntoIterator<Item = &'a String>) {
        self.rotated_ellipse.add(layers);
    }

    /// Record that D-4's correction changed `area`.
    pub fn add_composite_mask_area(&mut self, area: &str) {
        self.composite_mask.add([&area.to_string()]);
    }

    /// Record that the D-5 network-share approximation changed `area`.
    pub fn add_face_mann_area(&mut self, area: &str) {
        self.face_mann.add([&area.to_string()]);
    }

    /// The ids of the corrections that changed something (for the HDF attribute).
    pub fn applied_ids(&self) -> Vec<&'static str> {
        self.all()
            .iter()
            .zip(TABLE)
            .filter(|(o, _)| !o.changed.is_empty())
            .map(|(_, t)| t.0)
            .collect()
    }

    /// The `corrections` array.
    pub fn to_json(&self) -> Value {
        Value::Array(
            self.all()
                .iter()
                .zip(TABLE)
                .filter(|(o, _)| !o.changed.is_empty())
                .map(|(o, (id, name, key))| json!({"id": id, "name": name, key: o.changed}))
                .collect(),
        )
    }

    /// Print one stderr line per requested correction and add `corrections` to a report.
    pub fn emit(&self, report: &mut Value) {
        for (o, (id, name, key)) in self.all().iter().zip(TABLE) {
            if !o.requested {
                continue;
            }
            let producer = if id == FACE_MANN_ID {
                "local-disk HEC-RAS"
            } else {
                "native HEC-RAS"
            };
            if o.changed.is_empty() {
                eprintln!(
                    "ras-preprocess: correction {id} ({name}) requested; it changed nothing, output equals {producer}"
                );
            } else {
                eprintln!(
                    "ras-preprocess: correction {id} ({name}) applied: results differ from {producer} for {key}: {}",
                    o.changed.join(", ")
                );
            }
        }
        if let Some(obj) = report.as_object_mut() {
            obj.insert("corrections".into(), self.to_json());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_by_default() {
        let c = Corrections::default();
        assert_eq!(c.ellipse_rule(), EllipseCrossingRule::Native);
        let mut r = json!({});
        c.emit(&mut r);
        assert_eq!(r["corrections"], json!([]));
        assert!(c.applied_ids().is_empty());
    }

    #[test]
    fn requested_but_unchanged_is_empty() {
        let c = Corrections::with_stage2(true, true, true);
        assert_eq!(c.ellipse_rule(), EllipseCrossingRule::Corrected);
        assert_eq!(c.to_json(), json!([]));
    }

    #[test]
    fn applied_lists_layers_once() {
        let mut c = Corrections::new(true);
        let a = vec!["Ell".to_string(), "E2".to_string()];
        c.add_layers(&a);
        c.add_layers(&a[..1]);
        let v = c.to_json();
        assert_eq!(
            v,
            json!([{"id": ROTATED_ELLIPSE_ID, "name": ROTATED_ELLIPSE_NAME, "layers": ["Ell", "E2"]}])
        );
        assert_eq!(c.applied_ids(), vec![ROTATED_ELLIPSE_ID]);
    }

    #[test]
    fn stage2_corrections_list_areas_in_order() {
        let mut c = Corrections::with_stage2(false, true, true);
        c.add_face_mann_area("A");
        c.add_composite_mask_area("A");
        c.add_composite_mask_area("A");
        assert_eq!(
            c.to_json(),
            json!([
                {"id": COMPOSITE_MASK_ID, "name": COMPOSITE_MASK_NAME, "areas": ["A"]},
                {"id": FACE_MANN_ID, "name": FACE_MANN_NAME, "areas": ["A"]},
            ])
        );
        assert_eq!(c.applied_ids(), vec![COMPOSITE_MASK_ID, FACE_MANN_ID]);
    }
}
