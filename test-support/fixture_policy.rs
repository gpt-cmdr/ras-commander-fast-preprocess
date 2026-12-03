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
