# Contributing

Thank you for your interest in ras-commander-fast-preprocess. The project is experimental, and
its central rule is that the engine reproduces native HEC-RAS output or refuses. Contributions
are welcome within that rule.

## Before you start

- Open an issue to discuss a new component, a change to the qualified scope, or a behaviour
  change before you send a large pull request.
- Bug reports are most useful with the engine version, the command line, the JSON report, and
  the HEC-RAS version that produced the input geometry.
- Use public models only (HEC-RAS example projects, FEMA BLE/eBFE, USGS releases) in issues,
  tests and evidence. Never commit client or confidential model data.

## Development

```text
cargo fmt --all
cargo clippy --workspace --all-targets
cargo test --workspace
```

Tests that need native fixtures skip themselves when the fixture is absent. A qualification run
sets `RAS_PREPROCESS_REQUIRE_FIXTURES=1` and runs `cargo test --workspace --release`, so that a
missing fixture fails instead of skipping. See [docs/usage.md](docs/usage.md#fixture-backed-tests)
for the fixture locations and environment variables. A strict run rewrites the parity reports
under `evidence/`; restore them (`git checkout -- evidence`) unless the change is meant to
refresh them.

## Changing what the engine computes

- A change to a qualified component must keep every native fixture comparison bitwise, or
  document the difference in the [validation record](docs/validation.md).
- A component becomes qualified only with evidence that native HEC-RAS output is reproduced:
  add it to `QUALIFIED` in `crates/ras-preprocess-cli/src/scope.rs`, and update
  [docs/known-gaps.md](docs/known-gaps.md) and the validation record in the same pull request.
- A native HEC-RAS defect is copied by default; a correction is an opt-in flag that records
  itself in the report and the output (see [docs/native-defects.md](docs/native-defects.md)).

## Pull requests

- Keep each pull request to one topic, with tests.
- CI runs `cargo fmt --check`, clippy and the fixture-free tests on Windows and Linux. Pull
  requests from forks do not run on the project's self-hosted runners; a maintainer runs the
  checks from a branch in this repository.
- By contributing you agree that your contribution is licensed under the MIT License of this
  repository.
