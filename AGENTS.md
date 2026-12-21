# ras-commander-fast-preprocess Agent Contract

Canonical instructions for coding agents working in `gpt-cmdr/ras-commander-fast-preprocess`.

## Engine CI Budget (<= 5 min, target ~2 min)

- **Hard rule:** Per-PR engine CI must finish in **<= 5 minutes** (target **~2 minutes**).
- Keep crates efficient, modular, and right-sized. Avoid heavy C/CMake build dependencies or unnecessary proc-macro/codegen bloat that slows cold or incremental builds.
- **Keep fixture/oracle suites off per-PR CI.** The fixture-backed qualification suite (`RAS_PREPROCESS_REQUIRE_FIXTURES=1 cargo test --workspace --release`) runs locally on CLB workstations before release and is never enabled in per-PR CI.
- Per-PR CI relies on `Swatinem/rust-cache@v2` for dependency caching, skips Cargo compilation on docs-only PRs (`*.md`, `docs/**`), and defers full `--release` CLI builds to `main` pushes and manual dispatches.
- Do not add large binary fixtures or slow unoptimized tests to default `cargo test --workspace --locked`.

## Scope Guards and Equivalence

- Every refusal guard lifted must first pass verified equivalence against real native HEC-RAS output (priority: **7.0.2**, then **6.6**, then **6.4.1**, plus **7.0.1** where in the existing matrix).
- Never weaken or bypass a scope guard without matching parity evidence and updated `docs/validation.md` and `docs/known-gaps.md`.

## Native HEC-RAS Execution and Privacy

- **RAS Commander First:** Drive all native HEC-RAS preprocessing and simulation through `ras-commander` APIs (`RasCmdr`, `RasProcess`, `GeomPreprocessor`, `Hdf*`). Never invoke `Ras.exe` or `RasProcess.exe` directly from ad hoc shell or subprocess glue.
- **One native job per host:** Serialize native HEC-RAS runs per host with a lock file; reuse retained references before capturing new ones.
- **Clean-room only:** Never commit vendor code, vendor assembly names, material derived from vendor binaries, or private analysis notes to this public repository. Private-only maintainer rules live outside the published tree.
- **Timings:** Never report benchmark timings from contended or virtualized hosts. Performance timings belong exclusively on the dedicated benchmark host under its booking/lock protocol.

## Working Discipline

- Work in isolated clones or worktrees on dedicated branches; never edit shared canonical repository checkouts directly.
- Run `cargo fmt --all --check`, `cargo clippy --workspace --all-targets --locked`, and `cargo test --workspace --locked` before opening or updating a PR.

## Documentation site

- The docs in `docs/` publish to https://rascommander.info/fastpreprocess/ on every push to `main`. The build infrastructure is in `CLB-Engineering-Corporation/ras-commander-docs`. A broken `mkdocs.yml` or a missing nav page fails the live build.
- The site build adds the shared cross-product theme (product switcher, `stylesheets/clb-branding.css`) into `docs/overrides/` at publish time. Keep `theme.custom_dir: docs/overrides` and the `extra_css` entry in `mkdocs.yml`, and do not copy the shared theme into this repository.
- User-facing guidance for ras-commander users stays on the ras-commander site (https://rascommander.info/ras/native-engine/#preprocess-engine); link to it rather than duplicating it here.
