//! Where the HEC-RAS 7.0.1 native oracle copies (the workstream J `validation\m` cases) live.
//! Integration tests include this file with
//! `#[path = "../../../test-support/oracle_root.rs"] mod oracle_root;`.
//!
//! `FAST_PREPROCESS_ORACLE_ROOT` sets the root; the older `RAS_PREPROCESS_RESIDUALS_ROOT` is still
//! read when it is unset. The default is the NAS copy. Tests only read these files: anything that
//! runs HEC-RAS or writes beside an oracle stages a local copy first.
#![allow(dead_code)]

#[path = "fixture_policy.rs"]
mod fixture_policy;

use std::path::PathBuf;

/// The NAS copy, moved from a local work folder on 2026-11-28.
pub const DEFAULT_ORACLE_ROOT: &str = r"<fixture root: set the environment variable>";

/// `FAST_PREPROCESS_ORACLE_ROOT`, else `RAS_PREPROCESS_RESIDUALS_ROOT`, else [`DEFAULT_ORACLE_ROOT`].
pub fn oracle_root() -> PathBuf {
    [
        "FAST_PREPROCESS_ORACLE_ROOT",
        "RAS_PREPROCESS_RESIDUALS_ROOT",
    ]
    .iter()
    .find_map(|v| std::env::var_os(v).filter(|s| !s.is_empty()))
    .map(PathBuf::from)
    .unwrap_or_else(|| PathBuf::from(DEFAULT_ORACLE_ROOT))
}

/// `<oracle root>/<rel>`, without checking that it exists. `rel` uses neutral case names
/// ([`fixture_policy::stored_path`] maps them to the store's names).
pub fn oracle_path(rel: &str) -> PathBuf {
    join_oracle_path(oracle_root(), &fixture_policy::stored_path(rel))
}

fn join_oracle_path(root: PathBuf, rel: &str) -> PathBuf {
    root.join(rel.replace('\\', "/"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oracle_relative_paths_accept_both_separators() {
        let root = PathBuf::from("fixtures");
        let expected = root.join("case").join("model.g01.hdf");
        for rel in [r"case\model.g01.hdf", "case/model.g01.hdf"] {
            assert_eq!(join_oracle_path(root.clone(), rel), expected);
        }
    }
}

/// `<oracle root>/<rel>` when it exists; otherwise reports the missing fixture.
pub fn oracle(rel: &str) -> Option<PathBuf> {
    let p = oracle_path(rel);
    if !p.exists() {
        fixture_policy::missing(format_args!("{} not found", p.display()));
        return None;
    }
    Some(p)
}
