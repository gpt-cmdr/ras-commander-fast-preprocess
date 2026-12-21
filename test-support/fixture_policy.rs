//! Fixture availability policy for integration tests.

/// Record one missing-fixture event. Use libtest's `--show-output` to see it for
/// passing tests, or set `RAS_PREPROCESS_REQUIRE_FIXTURES=1` for a strict run.
#[track_caller]
pub fn missing(details: std::fmt::Arguments<'_>) {
    if std::env::var("RAS_PREPROCESS_REQUIRE_FIXTURES").as_deref() == Ok("1") {
        panic!("FIXTURE_MISSING {details}");
    }
    eprintln!("FIXTURE_SKIP {details}");
}

/// The stored form of a fixture path written with neutral case names. A fixture store may keep
/// its cases under other folder or file names; an optional alias table renames whole path
/// components (one `neutral = stored` pair per line, `#` starts a comment). The table is the
/// file named by `RAS_PREPROCESS_FIXTURE_ALIASES`, else `test-support/fixture-aliases.txt` when
/// that file exists (it is not part of the published tree). Without a table the path is used
/// as written. Components are joined with `/`.
#[allow(dead_code)]
pub fn stored_path(rel: &str) -> String {
    let table = std::env::var_os("RAS_PREPROCESS_FIXTURE_ALIASES")
        .filter(|s| !s.is_empty())
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| {
            std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../test-support/fixture-aliases.txt")
        });
    let text = std::fs::read_to_string(table).unwrap_or_default();
    let aliases: Vec<(&str, &str)> = text
        .lines()
        .map(|l| l.split('#').next().unwrap_or("").trim())
        .filter_map(|l| l.split_once('='))
        .map(|(a, b)| (a.trim(), b.trim()))
        .collect();
    rel.split(['/', '\\'])
        .map(|c| aliases.iter().find(|(a, _)| *a == c).map_or(c, |&(_, b)| b))
        .collect::<Vec<_>>()
        .join("/")
}
