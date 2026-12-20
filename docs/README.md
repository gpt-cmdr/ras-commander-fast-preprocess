# Fast-Preprocess Documentation

<p align="center"><img src="images/logo/ras-commander-fast-preprocess_logo.svg" alt="RAS Commander Fast-Preprocess: Experimental Rust Geometry Preprocessor (Opt-In)" width="450"></p>

!!! warning "Experimental · Opt-In Only · Not for Regulatory Use"
    `ras-commander-fast-preprocess` (`ras-preprocess`) is an **experimental, opt-in** Rust
    geometry preprocessor for HEC-RAS 7.0.1 and 7.0.2. Native HEC-RAS remains the default in
    [RAS Commander](https://rascommander.info/ras/native-engine/#preprocess-engine). This engine
    is independent of HEC/USACE and is **not for regulatory use** (floodplain studies, permits,
    and regulatory submittals must use official HEC-RAS). Compare your own model against native
    HEC-RAS with `GeomPreprocessor.validate_rust_equivalence()` or `ras-preprocess all --compare`
    so you can decide whether its outputs are useful for your **research and non-regulatory** work.

Developer and qualification documentation for `ras-commander-fast-preprocess` (**Stage 1** of the
experimental Rust compute pipeline): it computes 2D face/cell hydraulic property tables, terrain
modifications, classification layers, mixed SA+2D tables, 7.0.2 1D cross-section/structure/pipe
tables, and carrier-free standalone geometry HDFs (`build-hdf`), refusing every unqualified
component fail-closed (exit code 3).

For user-facing Python integration in RAS Commander (`GeomPreprocessor`,
`RasCmdr.compute_plan(preprocess_engine="rust")`), see the
[Experimental Rust Geometry Preprocessing user guide](https://rascommander.info/ras/user-guide/experimental-rust-geometry-preprocessing/)
and [Native Engine Compatibility](https://rascommander.info/ras/engine-compatibility/).

## Guides and Qualification Records

| Page | Covers |
|---|---|
| [Usage](usage.md) | CLI subcommands (`inspect`, `all`, `build-hdf`, `write-back-1d`, `pipes`, `structures`, `xs-htab`), flags, scope rules, and JSON report schemas. |
| [Equivalence Record](equivalence.md) | Receipt-backed equivalence matrix for public HEC-RAS 7.0 examples, USGS ScienceBase models, and 2D/SA+2D/pipe models. |
| [Validation Record](validation.md) | Detailed per-workstream bitwise comparison evidence and coverage gaps against native HEC-RAS. |
| [Known Gaps](known-gaps.md) | Every refused component class, why it is refused, and current scope limits. |
| [Native Defects](native-defects.md) | Documented HEC-RAS 7.0.1/7.0.2 defects reproduced by default for parity and optional correction flags. |
| [Specification](specification.md) | Geometry preprocessing algorithms, data layouts, and table-generation rules. |

## Benchmarks and Research

| Page | Covers |
|---|---|
| [Thread Scaling (2026-12-04)](benchmarks/2026-12-04-thread-scaling.md) | 1–8 thread scaling, per-stage breakdown, and peak memory across 10 public models (`18k–1.51M` cells). |
| [Stage Profiling](stage-profiling.md) | Stage-level execution timing and bottleneck analysis. |
| [Native Worker Sweep](native-worker-sweep.md) | Native HEC-RAS worker-count comparison and determinism observations. |
| [Research Notes](research.md) | Background research and engineering notes. |
| [Roadmap](roadmap.md) | Planned scope expansions and upcoming work. |
| [Stock 7.0.2 Windows Ledger](evidence/stock-702-windows-ledger.md) | Retained frozen-geometry ledger receipts for HEC-RAS 7.0.2. |

## Related Experimental Pipeline Engines

- **Stage 2 — Plan Pre-Compute:** [Fast-Precompute Docs](https://rascommander.info/fastprecompute/) (`ras-commander-fast-precompute`)
- **Stage 3 — Unsteady Solver & L1/L2 Harness:** [Fast-Unsteady Docs](https://rascommander.info/fastunsteady/) (`ras-commander-fast-unsteady`)
- **RAS Commander Native Rust Engines Overview:** [rascommander.info/ras/native-engine/](https://rascommander.info/ras/native-engine/)
