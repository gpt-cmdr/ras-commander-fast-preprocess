//! HEC-RAS version check of an input geometry HDF.
//!
//! The 2D engine follows HEC-RAS 7.0.2 ordering for the Stage 1 ground-line `System Name` rule
//! and the calibration region `Internal Cells` table. A notice reports when the ground-line
//! rule changes the result ([`crate::notices`]). A 7.0.1 region comparison allows a permutation
//! within each bin. An input whose root `File Version` is not exactly one of
//! [`SUPPORTED_FILE_VERSIONS`] (including a missing or empty label) normally gets a warning
//! on stderr and a `version_warning` in the JSON report; `--require-supported-version` (hidden
//! alias `--require-701`) makes it an error. HEC-RAS 6.4.x and older are always refused.
//!
//! The label records the HEC-RAS version that created or last fully rewrote the file. A RAS Mapper
//! property-table recompute does not update it, so a 7.0.1- or 7.0.2-preprocessed file can still
//! carry an older label (workstream L: the Upper Guadalupe 3 7.0.1 Mapper oracle keeps
//! `HEC-RAS 6.3.1 September 2022`: 7.0.2 Mapper recomputes keep the 7.0.1, 6.5
//! and 6.3.1 labels).

use std::path::Path;

use anyhow::bail;
use ras_commander_fast_preprocess_hdf::GeometryHdf;
use serde_json::{Value, json};

pub const V66: &str = "HEC-RAS 6.6 September 2024";
pub const V701: &str = "HEC-RAS 7.0.1 June 2026";
pub const V702: &str = "HEC-RAS 7.0.2 October 2026";

/// Labels qualified for the 2D property-table engine. Other components have narrower gates.
pub const SUPPORTED_FILE_VERSIONS: [&str; 3] = [V66, V701, V702];

/// Older releases with known defects must fail even without strict version checking.
fn obsolete(label: &str) -> bool {
    let Some(release) = label
        .strip_prefix("HEC-RAS ")
        .and_then(|s| s.split_whitespace().next())
    else {
        return false;
    };
    let mut parts = release.split('.');
    let major = parts.next().and_then(|s| s.parse::<u32>().ok());
    let minor = parts.next().and_then(|s| s.parse::<u32>().ok());
    matches!((major, minor), (Some(0..=5), _) | (Some(6), Some(0..=4)))
}

/// The outcome of the check, recorded in the JSON report.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VersionCheck {
    /// The root `File Version` as stored (padding removed); `None` when absent or empty.
    pub file_version: Option<String>,
    /// The warning printed to stderr; `None` for a supported label.
    pub warning: Option<String>,
}

impl VersionCheck {
    /// Classify a `File Version` label of the file at `path`.
    pub fn classify(path: &Path, file_version: Option<&str>) -> Self {
        let file_version = file_version
            .map(|v| {
                v.trim_matches(|c: char| c == '\0' || c.is_whitespace())
                    .to_string()
            })
            .filter(|v| !v.is_empty());
        let warning = match file_version.as_deref() {
            Some(v) if SUPPORTED_FILE_VERSIONS.contains(&v) => None,
            other => Some(format!(
                "{}: {}; this engine reproduces HEC-RAS 7.0.1 and 7.0.2 geometry preprocessing and qualified 6.6 2D tables \
                 (following 7.0.2 where it fixed a 7.0.1 defect), and its results may differ \
                 from the native preprocessing of other HEC-RAS versions (the label records the version \
                 that created the file, not necessarily the last preprocessor; \
                 --require-supported-version makes this an error)",
                path.display(),
                describe(other),
            )),
        };
        Self {
            file_version,
            warning,
        }
    }

    pub fn legacy_2d(&self) -> bool {
        self.file_version.as_deref() == Some(V66)
    }

    /// Add `file_version` and `version_warning` to a JSON report object.
    pub fn record(&self, report: &mut Value) {
        if let Some(obj) = report.as_object_mut() {
            obj.insert("file_version".into(), json!(self.file_version));
            obj.insert("version_warning".into(), json!(self.warning));
        }
    }
}

fn describe(file_version: Option<&str>) -> String {
    let supported = SUPPORTED_FILE_VERSIONS
        .iter()
        .map(|v| format!("\"{v}\""))
        .collect::<Vec<_>>()
        .join(" or ");
    match file_version {
        Some(v) => format!("File Version is \"{v}\", not {supported}"),
        None => "File Version attribute is missing or empty".into(),
    }
}

/// Check an opened geometry HDF: warn on stderr, or fail under `require_supported`.
pub fn check(g: &GeometryHdf, require_supported: bool) -> anyhow::Result<VersionCheck> {
    let root = g.root_attributes()?;
    let c = VersionCheck::classify(g.path(), root.file_version.as_deref());
    if c.warning.is_some() {
        if !require_supported && c.file_version.as_deref().is_some_and(obsolete) {
            bail!(
                "{}: {}. HEC-RAS 6.4.x and earlier are unsupported (nothing was written)",
                g.path().display(),
                describe(c.file_version.as_deref())
            );
        }
        if require_supported {
            bail!(
                "{}: {}; --require-supported-version accepts only HEC-RAS 6.6 (2D), 7.0.1 and 7.0.2 \
                 geometry (nothing was written)",
                g.path().display(),
                describe(c.file_version.as_deref()),
            );
        }
        eprintln!(
            "ras-preprocess: warning: {}",
            c.warning.as_deref().unwrap_or_default()
        );
    }
    Ok(c)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn classify(v: Option<&str>) -> VersionCheck {
        VersionCheck::classify(Path::new("m.g01.hdf"), v)
    }

    #[test]
    fn supported_labels_have_no_warning() {
        for v in SUPPORTED_FILE_VERSIONS {
            let c = classify(Some(v));
            assert_eq!(c.file_version.as_deref(), Some(v));
            assert!(c.warning.is_none(), "{v}");
        }
        assert!(classify(Some("HEC-RAS 7.0.1 June 2026")).warning.is_none());
        assert!(
            classify(Some("HEC-RAS 7.0.2 October 2026"))
                .warning
                .is_none()
        );
    }

    #[test]
    fn padding_is_ignored() {
        assert!(
            classify(Some("HEC-RAS 7.0.1 June 2026\0\0"))
                .warning
                .is_none()
        );
        assert!(
            classify(Some(" HEC-RAS 7.0.2 October 2026 "))
                .warning
                .is_none()
        );
    }

    #[test]
    fn other_versions_warn() {
        for v in [
            "HEC-RAS 7.0 April 2026",
            "HEC-RAS 6.6 September 2025",
            "HEC-RAS 6.4.1 June 2023",
            "HEC-RAS 6.3.1 September 2022",
            "HEC-RAS 7.0.2 2027",
            "HEC-RAS 7.0.3 January 2027",
            "hec-ras 7.0.1 june 2026",
        ] {
            let c = classify(Some(v));
            let w = c.warning.expect(v);
            assert!(
                w.contains("m.g01.hdf")
                    && w.contains(v)
                    && w.contains("HEC-RAS 7.0.1 June 2026")
                    && w.contains("HEC-RAS 7.0.2 October 2026"),
                "{w}"
            );
            assert_eq!(c.file_version.as_deref(), Some(v));
        }
    }

    #[test]
    fn missing_or_empty_warns() {
        for v in [None, Some(""), Some("\0\0 ")] {
            let c = classify(v);
            assert!(c.file_version.is_none(), "{v:?}");
            assert!(c.warning.unwrap().contains("missing or empty"), "{v:?}");
        }
    }

    #[test]
    fn record_adds_fields() {
        let mut r = json!({"geometry": "x"});
        classify(Some("HEC-RAS 6.6 September 2024")).record(&mut r);
        assert_eq!(r["file_version"], "HEC-RAS 6.6 September 2024");
        assert!(r["version_warning"].is_null());
        assert!(classify(Some(" HEC-RAS 6.6 September 2024\0")).legacy_2d());
        assert!(
            r.get("target_ras_version").is_none() && r.get("ground_line_system_rule").is_none()
        );
        for v in SUPPORTED_FILE_VERSIONS {
            let mut r = json!({});
            classify(Some(v)).record(&mut r);
            assert!(r["version_warning"].is_null(), "{v}");
        }
    }
}
