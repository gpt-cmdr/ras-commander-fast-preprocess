//! User notices: facts about how the engine treated this geometry that the user should know.
//!
//! - [`GROUNDLINE_SYSTEM_NAME_ID`] (`stage1`, `all`). The engine always applies HEC-RAS
//!   7.0.2's fix for "Line Terrain Modifications Not Applying Profile In Multiple Systems"
//!   (7.0.2 Release Notes, Resolved Issues; `docs/native-defects.md` V-1); there is no 7.0.1
//!   mode. The notice fires only when the fix changes this geometry's result: some ground-line
//!   layer has a feature after its first multi-member `System Name` system, which HEC-RAS 7.0.1
//!   would have left out of the Stage 1 face profiles
//!   ([`ras_commander_fast_preprocess_stage4::mods::GroundLineSystemFix`]).
//! - [`COMPOSITE_MASK_ID`] (`all`). An area uses Composite LC and D-4's correction is off, so its
//!   Stage 2 composite values copy HEC-RAS's never-cleared cell mask, which depends on cell
//!   order and on RAS Mapper's worker-thread count. The notice states the count assumed
//!   (`--hecras-workers`) and points to `--correct-composite-mask` (`docs/native-defects.md` D-4).
//!
//! - [`MFN_NETWORK_SHARE_ID`] (`all`). An MFN area has a different number of calibration rows
//!   and land-cover classes. Network-share HEC-RAS may drop the polyline base overrides (D-5).
//! - [`LONG_FACE_INTEGRATION_ID`] (`all`). Stage 3 integrates long faces serially. Native
//!   7.0.1 and 7.0.2 can produce different area tables and low-elevation centroids on
//!   these faces across repeated runs (L-1).
//!
//! Each notice that fires is printed once to stderr and recorded in the JSON report's `notices`
//! array (and the `all --out` bundle's `manifest.json`). `notices` is always present in the
//! `stage1`, `stage4` and `all` reports and in the manifest, as an empty array when nothing fired.
//! Stage 4 alone emits an empty array.

use std::collections::BTreeMap;

use ras_commander_fast_preprocess_core::is_long_face;
use ras_commander_fast_preprocess_hdf::Component;
use ras_commander_fast_preprocess_stage4::Terrain;
use ras_commander_fast_preprocess_terrain::stage2::D4_SCHEDULE_ENV;
use serde_json::{Value, json};

/// Notice id of the HEC-RAS 7.0.1 ground-line `System Name` defect.
pub const GROUNDLINE_SYSTEM_NAME_ID: &str = "hecras-7.0.1-groundline-system-name";

/// HEC-RAS 7.0.2 Release Notes, Resolved Issues. The issue has no anchor or page of its own
/// (checked 2026-11-29): it is a row of the page's "Major Issues" table under "14 Oct 2026
/// HEC-RAS 7.0.2 released". This is the version-pinned copy of
/// `https://www.hec.usace.army.mil/confluence/rasdocs/rasrn/latest/resolved-issues`.
pub const GROUNDLINE_SYSTEM_NAME_URL: &str =
    "https://www.hec.usace.army.mil/confluence/rasdocs/rasrn/7.0.2/resolved-issues";

/// The notice text, without the affected layers.
pub const GROUNDLINE_SYSTEM_NAME_MESSAGE: &str = "This geometry has line terrain modifications \
grouped by System Name. The ras-commander preprocessing engine includes HEC-RAS 7.0.2's fix for \
\"Line Terrain Modifications Not Applying Profile In Multiple Systems\" (HEC-RAS 7.0.2 Release \
Notes, Resolved Issues): HEC-RAS 7.0.1 sometimes did not apply the correct profile to cut \
profile lines and face property tables when the System Name column is used. Results match \
HEC-RAS 7.0.2 and can differ from HEC-RAS 7.0.1 output for the affected layers.";

/// Notice id of D-4's worker dependence (Composite LC with the native mask rule).
pub const COMPOSITE_MASK_ID: &str = "hecras-composite-mask-worker-dependent";

/// Notice id of the network-share MFN base override drop (D-5).
pub const MFN_NETWORK_SHARE_ID: &str = "hecras-network-share-mfn-overrides";

/// Notice id of the native long-face integration race (L-1).
pub const LONG_FACE_INTEGRATION_ID: &str = "hecras-long-face-integration-race";

/// Notice id when `RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS` lifts component refusals.
pub const ENV_ALLOW_UNQUALIFIED_ID: &str = "env-allow-unqualified-components";

/// Notice id when `RAS_PREPROCESS_D4_SCHEDULE` overrides the Stage 2 Composite LC schedule.
pub const ENV_D4_SCHEDULE_ID: &str = "env-d4-schedule-override";

const LONG_FACE_INTEGRATION_MESSAGE: &str = "The engine integrates long face profiles in \
segment order. HEC-RAS 7.0.1 and 7.0.2 can vary the area-elevation tables and low-elevation \
centroids between runs on these faces (defect L-1).";

const MFN_NETWORK_SHARE_MESSAGE: &str = "This geometry uses Multiple Face Mann n and has \
a different number of calibration rows and land-cover classes. HEC-RAS may ignore LCMann base \
overrides for face Manning's n when the project runs from a network share (defect D-5). The engine \
applies the overrides by default, following HEC-RAS on a local disk.";

/// The D-4 notice text for `workers` assumed RAS Mapper worker threads on `processors` processors.
pub fn composite_mask_message(workers: usize, processors: usize) -> String {
    let threads = if workers == 1 {
        "1 worker thread".to_string()
    } else {
        format!("{workers} worker threads")
    };
    format!(
        "This geometry uses Composite LC Manning's n. HEC-RAS's own composite Manning's n and land-cover parameter values for it depend on the cell order, on the number of worker threads RAS Mapper uses and on the host's processor count, because HEC-RAS never clears its per-thread cell mask (defect D-4, unfixed in HEC-RAS 7.0.1 and 7.0.2). These results reproduce HEC-RAS run with {threads} (--hecras-workers) on a host with {processors} logical processors (--hecras-processors), following the .NET parallel loop's division of the cells among threads. That rule matched every native run measured (1 to 8, 12 and 16 workers on an 8-processor host, on three Bald Eagle geometries), so HEC-RAS's own values for another geometry or host may differ. Use --correct-composite-mask for values that do not depend on cell order, worker count or host."
    )
}

/// The notices collected over every 2D area and terrain a run processes.
#[derive(Debug, Default)]
pub struct Notices {
    /// Ground-line layers changed by the 7.0.2 fix, in first-seen order, without repeats.
    groundline_layers: Vec<String>,
    /// 2D areas whose Composite LC values copy D-4, and the worker count assumed.
    composite_mask_areas: Vec<String>,
    hecras_workers: usize,
    hecras_processors: usize,
    mfn_network_share_areas: Vec<String>,
    long_faces_by_area: BTreeMap<String, Vec<usize>>,
    env_allow_unqualified: Vec<String>,
    d4_schedule_override: Option<String>,
    d4_schedule_areas: Vec<String>,
}

impl Notices {
    /// Collect the notices of one opened terrain (a terrain shared by several 2D areas adds its
    /// layers once).
    pub fn add_terrain(&mut self, terrain: &Terrain) {
        let Some(m) = &terrain.modifications else {
            return;
        };
        for fix in &m.ground_line_system_fixes {
            if !self.groundline_layers.contains(&fix.layer) {
                self.groundline_layers.push(fix.layer.clone());
            }
        }
    }

    /// Record a 2D area whose Composite LC pass copies D-4 for `workers` RAS Mapper threads.
    pub fn add_composite_mask(&mut self, area: &str, workers: usize, processors: usize) {
        self.hecras_workers = workers;
        self.hecras_processors = processors;
        if !self.composite_mask_areas.iter().any(|a| a == area) {
            self.composite_mask_areas.push(area.to_string());
        }
    }

    /// Record an MFN area with mismatched calibration and class counts.
    pub fn add_mfn_network_share(&mut self, area: &str) {
        if !self.mfn_network_share_areas.iter().any(|a| a == area) {
            self.mfn_network_share_areas.push(area.to_string());
        }
    }

    /// Record zero-based face IDs from the profile counts used in Stage 3.
    pub fn add_long_faces(&mut self, area: &str, profile_info: &[[i32; 2]]) {
        let faces: Vec<_> = profile_info
            .iter()
            .enumerate()
            .filter(|&(_, &[_, count])| usize::try_from(count).is_ok_and(is_long_face))
            .map(|(face, _)| face)
            .collect();
        if !faces.is_empty() {
            self.long_faces_by_area.insert(area.to_string(), faces);
        }
    }

    /// Record that `RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS` lifted component refusals.
    pub fn add_env_allow_unqualified(&mut self, components: &[Component]) {
        for component in components {
            let id = component.id().to_string();
            if !self.env_allow_unqualified.contains(&id) {
                self.env_allow_unqualified.push(id);
            }
        }
    }

    /// Record that `RAS_PREPROCESS_D4_SCHEDULE` overrode the Stage 2 Composite LC schedule.
    pub fn add_d4_schedule_override(&mut self, area: &str, schedule: &str) {
        self.d4_schedule_override = Some(schedule.to_string());
        if !self.d4_schedule_areas.iter().any(|a| a == area) {
            self.d4_schedule_areas.push(area.to_string());
        }
    }

    /// The `notices` array of the JSON report.
    pub fn to_json(&self) -> Value {
        let mut v = Vec::new();
        if !self.groundline_layers.is_empty() {
            v.push(json!({
                "id": GROUNDLINE_SYSTEM_NAME_ID,
                "message": format!("{GROUNDLINE_SYSTEM_NAME_MESSAGE} {GROUNDLINE_SYSTEM_NAME_URL}"),
                "url": GROUNDLINE_SYSTEM_NAME_URL,
                "layers": self.groundline_layers,
            }));
        }
        if !self.composite_mask_areas.is_empty() {
            v.push(json!({
                "id": COMPOSITE_MASK_ID,
                "message": composite_mask_message(self.hecras_workers, self.hecras_processors),
                "areas": self.composite_mask_areas,
                "hecras_workers": self.hecras_workers,
                "hecras_processors": self.hecras_processors,
            }));
        }
        if !self.mfn_network_share_areas.is_empty() {
            v.push(json!({
                "id": MFN_NETWORK_SHARE_ID,
                "message": MFN_NETWORK_SHARE_MESSAGE,
                "areas": self.mfn_network_share_areas,
            }));
        }
        if !self.long_faces_by_area.is_empty() {
            v.push(json!({
                "id": LONG_FACE_INTEGRATION_ID,
                "message": LONG_FACE_INTEGRATION_MESSAGE,
                "faces_by_area": self.long_faces_by_area,
            }));
        }
        if !self.env_allow_unqualified.is_empty() {
            let env_var = crate::scope::ALLOW_ENV;
            v.push(json!({
                "id": ENV_ALLOW_UNQUALIFIED_ID,
                "env_var": env_var,
                "components": self.env_allow_unqualified,
                "message": format!(
                    "{env_var} is active in the environment and lifts component refusal guards for: {}. Outputs are for validation only.",
                    self.env_allow_unqualified.join(", ")
                ),
            }));
        }
        if let Some(schedule) = &self.d4_schedule_override {
            v.push(json!({
                "id": ENV_D4_SCHEDULE_ID,
                "env_var": D4_SCHEDULE_ENV,
                "schedule": schedule,
                "areas": self.d4_schedule_areas,
                "message": format!(
                    "{D4_SCHEDULE_ENV} is active in the environment and overrode the Stage 2 Composite LC partition schedule ({schedule}); results may differ from default HEC-RAS reproduction."
                ),
            }));
        }
        Value::Array(v)
    }

    /// Print each notice once to stderr and add the `notices` array to a JSON report object.
    pub fn emit(&self, report: &mut Value) {
        if !self.groundline_layers.is_empty() {
            eprintln!(
                "ras-preprocess: notice: {GROUNDLINE_SYSTEM_NAME_MESSAGE} Affected layers: {}. {GROUNDLINE_SYSTEM_NAME_URL}",
                self.groundline_layers.join(", ")
            );
        }
        if !self.composite_mask_areas.is_empty() {
            eprintln!(
                "ras-preprocess: notice: {} Affected 2D areas: {}.",
                composite_mask_message(self.hecras_workers, self.hecras_processors),
                self.composite_mask_areas.join(", ")
            );
        }
        if !self.mfn_network_share_areas.is_empty() {
            eprintln!(
                "ras-preprocess: notice: {MFN_NETWORK_SHARE_MESSAGE} Affected 2D areas: {}.",
                self.mfn_network_share_areas.join(", ")
            );
        }
        if !self.long_faces_by_area.is_empty() {
            let areas: Vec<_> = self.long_faces_by_area.keys().map(String::as_str).collect();
            eprintln!(
                "ras-preprocess: notice: {LONG_FACE_INTEGRATION_MESSAGE} Affected 2D areas: {}.",
                areas.join(", ")
            );
        }
        if !self.env_allow_unqualified.is_empty() {
            eprintln!(
                "ras-preprocess: notice: {} is active in the environment and lifts component refusal guards for: {}. Outputs are for validation only.",
                crate::scope::ALLOW_ENV,
                self.env_allow_unqualified.join(", ")
            );
        }
        if let Some(schedule) = &self.d4_schedule_override {
            eprintln!(
                "ras-preprocess: notice: {D4_SCHEDULE_ENV} is active in the environment and overrode the Stage 2 Composite LC partition schedule ({schedule}). Affected 2D areas: {}.",
                self.d4_schedule_areas.join(", ")
            );
        }
        if let Some(obj) = report.as_object_mut() {
            obj.insert("notices".into(), self.to_json());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_notices_are_an_empty_array() {
        let mut r = json!({});
        Notices::default().emit(&mut r);
        assert_eq!(r["notices"], json!([]));
    }

    #[test]
    fn composite_mask_notice() {
        let mut n = Notices::default();
        n.add_composite_mask("BaldEagleCr", 1, 8);
        n.add_composite_mask("BaldEagleCr", 1, 8);
        let v = n.to_json();
        assert_eq!(v.as_array().unwrap().len(), 1);
        assert_eq!(v[0]["id"], COMPOSITE_MASK_ID);
        assert_eq!(v[0]["areas"], json!(["BaldEagleCr"]));
        assert_eq!(v[0]["hecras_workers"], 1);
        let m = v[0]["message"].as_str().unwrap();
        assert!(
            m.contains("1 worker thread (")
                && m.contains("may differ")
                && m.contains("--correct-composite-mask"),
            "{m}"
        );
        assert!(composite_mask_message(4, 8).contains("4 worker threads"));
        assert!(composite_mask_message(4, 8).contains("8 logical processors"));
    }

    #[test]
    fn long_face_notice_ignores_profiles_at_or_below_the_native_threshold() {
        let mut notices = Notices::default();
        notices.add_long_faces("Short", &[[0, 2], [2, 1000]]);
        assert_eq!(notices.to_json(), json!([]));
    }

    #[test]
    fn long_face_notice_groups_zero_based_face_ids_by_area() {
        let mut notices = Notices::default();
        notices.add_long_faces("First", &[[0, 2], [2, 1000], [1002, 1001], [2003, 1301]]);
        notices.add_long_faces("Second", &[[0, 1010], [1010, 2]]);
        let mut report = json!({});
        notices.emit(&mut report);
        let notices = report["notices"].as_array().unwrap();
        assert_eq!(notices.len(), 1);
        assert_eq!(notices[0]["id"], LONG_FACE_INTEGRATION_ID);
        assert_eq!(
            notices[0]["faces_by_area"],
            json!({"First": [2, 3], "Second": [0]})
        );
    }

    #[test]
    fn groundline_notice_lists_layers_once() {
        let n = Notices {
            groundline_layers: vec!["Levees".into(), "Channels".into()],
            ..Default::default()
        };
        let v = n.to_json();
        assert_eq!(v.as_array().unwrap().len(), 1);
        assert_eq!(v[0]["id"], GROUNDLINE_SYSTEM_NAME_ID);
        assert_eq!(v[0]["url"], GROUNDLINE_SYSTEM_NAME_URL);
        assert_eq!(v[0]["layers"], json!(["Levees", "Channels"]));
        let m = v[0]["message"].as_str().unwrap();
        assert!(
            m.contains("Line Terrain Modifications Not Applying Profile In Multiple Systems"),
            "{m}"
        );
        assert!(m.ends_with(GROUNDLINE_SYSTEM_NAME_URL), "{m}");
    }

    #[test]
    fn env_override_notices_record_env_vars_and_deduplicate() {
        let mut n = Notices::default();
        n.add_env_allow_unqualified(&[Component::Bridges, Component::Bridges, Component::Culverts]);
        n.add_d4_schedule_override("BaldEagleCr", "0-100@0;100-200@1");
        n.add_d4_schedule_override("BaldEagleCr", "0-100@0;100-200@1");
        let mut report = json!({});
        n.emit(&mut report);
        let arr = report["notices"].as_array().unwrap();
        assert_eq!(arr.len(), 2);
        assert_eq!(arr[0]["id"], ENV_ALLOW_UNQUALIFIED_ID);
        assert_eq!(arr[0]["env_var"], crate::scope::ALLOW_ENV);
        assert_eq!(arr[0]["components"], json!(["bridges", "culverts"]));
        assert_eq!(arr[1]["id"], ENV_D4_SCHEDULE_ID);
        assert_eq!(arr[1]["env_var"], D4_SCHEDULE_ENV);
        assert_eq!(arr[1]["schedule"], "0-100@0;100-200@1");
        assert_eq!(arr[1]["areas"], json!(["BaldEagleCr"]));
    }
}
