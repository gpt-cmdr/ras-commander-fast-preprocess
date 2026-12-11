# Native preprocessor defects (HEC-RAS 7.0.1 and 7.0.2)

This register lists the defects found in the native HEC-RAS 7.0.1 2D geometry preprocessor while porting it to Rust, and how the Rust engine treats each one. The fixtures are listed in [oracles/README.md](../oracles/README.md).

## Policy

**Standing rule (maintainer decision, 2026-11-29).** A defect that HEC has fixed in a supported release is always followed, with a user notice when the fix changes the result (V-1). An unfixed defect observed in local-disk HEC-RAS is **copied by default**, so that output matches native HEC-RAS, and each such defect has its **own opt-in correction flag**. A correction that changes the output is recorded as `corrections` in the JSON report and `manifest.json`, on one stderr line, and as the root attribute `ras-commander Corrections` of any HDF file written ([README](../README.md#hec-ras-version-compatibility)). It applies to W-1 and D-4. D-5 depends on the producer location. The engine follows local-disk HEC-RAS. Defects whose native output is not reproducible (L-1, N-1: races) cannot be copied; the engine gives the deterministic, uncorrupted result for them.

| Flag | Defect | Library switch |
|---|---|---|
| `--correct-rotated-ellipse-crossings` | W-1 | `TerrainOptions::ellipse_crossings = EllipseCrossingRule::Corrected` |
| `--correct-composite-mask` | D-4 | `Stage2Options::composite_mask = CompositeMask::Fresh` |
| `--hecras-network-share-mfn-drop` | D-5 (network-share approximation) | `Stage2Options::mfn_base_overrides = MfnBaseOverrides::NetworkShareDropWhenMismatched` |
| `--correct-green-ampt-optional` | D-2 | `Stage2Options::correct_green_ampt_optional = true` |
| `bridge-htab --correct-transition-method-code` | B-1 (research only) | `BridgeSolver::correct_transition_codes = true` |

The library defaults match the CLI: `Stage2Options::default()` copies D-4 for one RAS Mapper worker and applies MFN base overrides. `Stage2Options::native_compatible()` aliases that default. `Stage2Options::corrected()` selects the D-4 fresh mask. The hidden `--mode corrected` selects the fresh mask and defaults to `--units root`.

**History (decision 2026-11-23, superseded on 2026-11-29 by workstream X).** D-4 and D-5 were corrected by default, with an opt-in native-compatible mode (`--mode native`, the CLI's default all along; `Stage2Options::default()` was the corrected profile). The corrected and native results are bitwise unchanged by the switch (workstream X).

| ID | Stage | Defect | Rust default | Other mode |
|---|---|---|---|---|
| L-1 | 3 | Long-face (>1,000 profile points) integration race | Deterministic serial integration | Always enabled, with notice `hecras-long-face-integration-race` |
| D-1 | 2 | `Property Tables LC Hash` never reported current | Emit the hash; currency rule under P1.5 | — |
| D-2 | 2 | Green-Ampt optional variables treated as mandatory | Native (fails as HEC-RAS does) | Correction: `--correct-green-ampt-optional` (workstream R2) |
| D-3 | 2 | Calibration-region priority differs between code paths | Native, per path (closed in R2) | None: no single intended order |
| **D-4** | 2 (runs in Stage 4) | Composite LC cell mask never cleared; **unfixed in 7.0.1 and 7.0.2** | **Native** (`CompositeMask::NativeStale { workers, processors }`: the .NET `Parallel.For` schedule; `--hecras-workers`, default 1; `--hecras-processors`, default 8), with a worker-count notice | Correction: `--correct-composite-mask` (`CompositeMask::Fresh`) |
| **D-5** | 2 | Network-share runs can lose MFN polyline `LCMann` overrides in 7.0.1 and 7.0.2 | **Local-disk native** (`MfnBaseOverrides::Applied`) | `--hecras-network-share-mfn-drop` approximates the share result for mismatched row counts |
| N-1 | 1 (persists into 3, 4) | Control-point quadtree race in polygon and ground-line modifications | Corrected (the uncorrupted, single-threaded result) | None; native output is not reproducible |
| N-2 | 1 | Tile-piece order depends on thread scheduling | Deterministic: ascending tile index (equals native under RAS Commander's 1-worker pool) | — |
| N-3 | 4 | Stitch-edge order uses a process-assigned CLR type id | Deterministic: K(9), fitted to every preprocessor oracle (workstream Q) | Diagnostic override: `--stitch-tin-type-id <T>` (`ResampleOptions::with_stitch_type_id`) |
| **W-1** | 1 (persists into 3, 4) | Rotated non-circular ellipse: the rotated-frame crossing is projected onto the unrotated face; **unfixed in 7.0.1 and 7.0.2** | **Native** (copied, bitwise against 7.0.2) | Correction: `--correct-rotated-ellipse-crossings` (`EllipseCrossingRule::Corrected`) |
| **V-1** | 1 (persists into 3, 4) | 7.0.1 skips ground-line features after the first multi-member `System Name` system in face profiles; **fixed in HEC-RAS 7.0.2** | **Corrected**: always the 7.0.2 rule, with a user notice when it changes the result | None, by maintainer decision (2026-11-29): no 7.0.1 mode |
| **B-1** | B1 bridge HTAB (research) | Regime-transition end-rule point keeps slot i + 1's old method code; **unfixed in 7.0.2** | **Native** (copied) | Correction: `bridge-htab --correct-transition-method-code` (`BridgeSolver::correct_transition_codes`) |

## D-4. Composite Manning's n: the cell mask is never cleared

**Where.** The `Composite LC` cell-average pass. This pass computes the area-weighted `Cells Center Manning's n` for real cells and, for every classification family, the per-cell parameters and dominant class. Families include infiltration (SCS, Green-Ampt, Deficit & Constant), percent impervious and sediment bed material. Native runs this pass after the Stage 4 cell loop, inside the Stage 4 timer.

**What native does.** For each cell, native fits a sub-grid of at most 100×100 pixels and rasterizes the cell polygon into a pixel mask. It then averages each layer's values over the masked pixels. The mask is a thread-local array of 10,000 booleans. It is allocated once per worker and **never cleared** between cells. Rasterizing a cell sets that cell's pixels to true but never resets the pixels left over from earlier cells. Each cell's average therefore also includes every pixel index set by any earlier cell on the same thread, applied to the current cell's sub-grid, which covers different ground.

**Why the output is unstable.** A cell's result depends on which cells the same thread processed before it since its mask was allocated, so it depends on the order in which native hands cells to threads and on how many threads it uses. The original reading was that cells go out in contiguous 4,000-cell chunks (the native routine), each chunk starting from a fresh mask. The native outputs do not show that: every run measured at worker limits 1 to 4 equals **one** mask carried through all real cells in index order, and the runs at limits 5 to 8 and 16 show other partitions (see the worker-count results below). The same geometry can therefore give different composite values with a different worker count.

**Evidence.** Every Bald Eagle 7.0.1 Composite LC fixture (`clc`, `both`, `ga-full-clc`) is reproduced bitwise by a stale mask carried from cell to cell. Workstream B modelled this as one fresh mask per 4,000-cell chunk; on these fixtures no 4,000-cell boundary changes any output, so the 4,000-cell and one-mask rules give the same values here (2026-11-29, below). The corrected rule, an empty mask for every cell, departs from native as follows (`evidence/stage2-parity/clc.json`, key `corrected_vs_native`):

| Dataset | Cells matching native | Example (corrected vs native) |
|---|---:|---|
| `Cells Center Manning's n` | 17,413 / 19,597 (88.9%) | 0.08637 vs 0.08559 |
| SCS `Curve Number` | 16,094 / 18,066 (89.1%) | 66.35 vs 66.38 |
| SCS `Abstraction Ratio` | 15,920 / 18,066 (88.1%) | 0.1788 vs 0.1776 |
| `Percent Impervious` | 16,998 / 18,066 (94.1%) | 1.77 vs 2.06 |
| Green-Ampt `Wetting Front Suction` | 17,032 / 18,066 (94.3%) | 8.26 vs 7.93 |
| Infiltration `Cell Center Classifications` (dominant class) | 17,836 / 18,066 (98.7%) | class 17 vs 49 |

About one cell in nine gets a composite value that mixes in pixels from earlier cells. The dominant class changes on about 1.3% of cells. Without Composite LC (point sampling only), native has no such state and Rust matches it bitwise in both modes.

The clean-mask values were also compared directly with the native arrays (`evidence/d4-clean-mask-vs-native-clc-701.json`, `scripts/d4_clean_compare.py`). Of 18,066 real cells, 2,184 (12.1%) differ in `Cells Center Manning's n`, by up to 0.0170 (0.1310 clean vs 0.1140 native, 24% of the native value). `Curve Number` differs on 1,972 cells (10.9%) by up to 10.05; `Percent Impervious` on 1,068 cells (5.9%) by up to 19.76 percentage points. No differing cell is a chunk start (0, 4,000, 8,000, 12,000, 16,000).

**Native worker-count dependence (open item 2, 2026-11-23).** The Bald Eagle `clc` fixture was replayed natively with `scripts/native_benchmark.py` at worker limits 1, 8, 2, 4, 8 and 1, each on a fresh copy of `be701-clc/run1` (`--support` stages the soil-group layer that `Infiltration.hdf` depends on; without it RAS Mapper blocks on a "Could not find required data file" dialog). Results (`evidence/d4-native-worker-dependence-701.json`, `scripts/d4_worker_compare.py`):

- Limits 1, 2 and 4 gave bitwise-identical composite outputs, equal to the archived `run1`/`run2`.
- Both limit-8 runs were identical to each other and differed from the lower limits in exactly **one** real cell, index 10,000: `Cells Center Manning's n` 0.04826621 → 0.0454431 (−5.8%), `Curve Number` 72.6142 → 72.93671, `Abstraction Ratio` 0.19033816 → 0.19841589, `Percent Impervious` 1.2474645 → 0.17405063. Dominant classes, face datasets and every other tracked dataset were unchanged.
- The limit-8 values of cell 10,000 equal the clean-mask values bitwise. At limit 8 the cell therefore appears to have started from an empty mask, while at limits 1–4 it inherited mask entries from cells 8,000–9,999.

The 2026-11-23 reading of this result ("limits 1, 2 and 4 all match one fresh mask per 4,000-cell chunk") is superseded by the study below: those runs equal one mask through every cell just as well. A defect report for HEC is in `reports/hecras-701-composite-lc-mask-defect.pdf`.

**Partition study (2026-11-29).** Native 7.0.1 was rerun through RAS Commander (`RasMap.recompute_property_tables`, worker limit set through RAS Commander's `worker_environment`) on a CLB host (8 logical CPUs): Bald Eagle g01 with Composite LC and Multiple Face Mann n (`be-g01-clcmfn`, 87,039 real cells) at limits 1, 2, 4, 8, 1, 8 (`scripts/d4_partition/native_workers.py`), and `clc` at limits 8, 3, 5, 6, 7, 16, 8, 1, 2, 4 (`scripts/native_benchmark.py`). Each run was compared, in every per-cell Composite LC dataset, with the engine's values under three partitions: one mask for all cells, a fresh mask every 4,000 cells, and every 10,000 cells (`scripts/d4_partition/summarize.py`; [partition-rule-701.json](../evidence/d4-partition/partition-rule-701.json), 25 native runs):

| Geometry | Worker limits | Runs | One mask | 4,000-cell partitions | 10,000-cell partitions |
|---|---|---:|---|---|---|
| g01 Composite LC + MFN | 1 (incl. the J oracle), 2, 4, 8 | 7 | bitwise | cells 68,000 and 68,001 differ | bitwise |
| `clc` | 1 (incl. fixture run1, run2), 2, 3, 4 | 10 | bitwise | bitwise | cell 10,000 differs |
| `clc` | 5, 6, 7, 8 | 7 | cell 10,000 differs | cell 10,000 differs | bitwise |
| `clc` | 16 | 1 | 72 cells differ | 72 cells differ | 71 cells differ |

- **Limits 1 to 4:** every run equals one mask carried through every real cell. On g01 the 4,000-cell rule fails at 68,000 (this was the J residual, `Cells Center Manning's n` up to 0.0039); the one-mask rule is bitwise there. Fresh masks every 100, 250, 500, 1,000 or 2,000 cells each change the output somewhere on both geometries; the limit-1 natives have no fresh mask at any of those positions where one would show.
- **Limits 5 to 8 on `clc`:** a second mask starts at cell 10,000, and nowhere else visible. On g01 at limit 8, the one-mask and 10,000-cell rules both match (no 10,000-cell boundary changes g01's output), so g01 does not discriminate.
- **Limit 16 on `clc`:** fresh masks at about every 1,000 cells, except at 15,000. Not reproduced.
- **Determinism:** every repeat gave bitwise-identical tables: g01 limit 1 three times (with the J oracle), limit 8 twice, every dataset; `clc` limit 1 five times, limit 8 four times, limits 2 and 4 twice each.
- **Rule (2026-11-29).** At limits 1 to 4, one mask for the whole pass; above 4 not determined, so the engine then refused worker counts above 4 with Composite LC. Superseded by the `Parallel.For` schedule rule (workstream R2, below), which gives the same values at 1 to 4.

**The rule at every worker count (workstream R2, 2026-12-01).** Native 7.0.2 was rerun through RAS Commander on a CLB host (8 logical CPUs), 20 runs:
- `clc` at limits 4, 5, 6, 7, 8, 12 and 16 (5–8 byte-identical to 7.0.1; 16 has the same 72 cells as 7.0.1);
- g01 with Composite LC and MFN at 4, 5, 8, 12 and 16;
- a new case, Bald Eagle g02 with Composite LC (28,449 real cells), at 1, 4, 5, 8, 8, 10, 12 and 16.

At limits 12 and 16 on `clc`, cells 7,000 and 15,000 start from neither a fresh nor the running mask. They start from the mask of the thread that processed the 66-cell tail (cells 18,000–18,065). That identified the scheduler: the .NET Framework `Parallel.For` range partitioning, over the native parallel loop blocks of 1,000 cells.
- **Ranges.** The blocks are cut into ranges of ⌊blocks / Environment.ProcessorCount⌋ blocks (a count of 1 counts as 2); the last range takes the remainder. On `clc`: 19 blocks, 10 ranges of 2,000 cells.
- **Workers.** There are W + 1 workers: the W pool threads plus the calling thread. Worker k starts in range k mod ranges.
- **Requests.** Each request takes the next unclaimed blocks of the worker's current range: 1 block first, then twice as many on each later request, up to 16. When the range is used up, the worker moves to the next range, in order, wrapping around.
- **Masks.** Each thread's mask carries across every block it processes.
- **Fit to the observations.** Worker 5 starts fresh at 10,000 from W = 5. Worker 9 starts fresh at the tail, 18,000, from W = 9. Having finished first, it takes the second block of range 3 (7,000) at W = 12, or of range 7 (15,000) at W = 16, where worker 13 has already started fresh at 7,000. At W ≤ 4 the fresh starts (0, 2,000, …, 8,000) change no cell, which is why one mask matched.

The engine simulates this schedule (`dotnet_parallel_for_schedule`): requests are served in time order, a block taking as long as its cells, ties to the lower worker. It is bitwise with all 20 runs in every per-cell Composite LC dataset (`evidence/d4-partition/schedule-check-*-702.json`, `scripts/d4_partition/schedule_check.py`).
- g01 and g02 do not discriminate. Every limit gives the same values there, natively and in the engine.
- The processor count could not be varied: RAS Mapper targets .NET Framework 4.7.2, which ignores `DOTNET_PROCESSOR_COUNT`. Its role is the documented `Parallel.For` behaviour, fitted at 8.
- The 1,000-cell block is measured on one cell count.

**Effect on models.** The affected quantities are solver inputs: cell-centre Manning's n and every infiltration and impervious parameter. Native results with Composite LC on can therefore depend on cell numbering, chunk boundaries and worker count.

The effect on a solved model was measured on Bald Eagle p03 (2-hour dam-break plan, diffusion wave, 18,066 cells) with the `clc` geometry, on 2026-11-23. Rust Stage 2–4 tables were written into staged `.g09.hdf` copies with `scripts/hdf_writeback.py`, and each copy was solved with `RasCmdr.compute_plan(dest_folder=..., force_rerun=True)` on HEC-RAS 7.0.1. Every run reported "Mesh property tables are current". The native-compatible tables are byte-identical to native, so the native-compatible run is the baseline. The corrected run differs from it in 2,184 values of `Cells Center Manning's n`, about 2,000 values of each SCS infiltration parameter, 1,068 values of `Percent Impervious`, and 183–230 dominant classes. Script: `scripts/solver_full_rust.py`.
- **Plan as shipped (no precipitation).** The corrected run is bitwise identical to native in WSE, depth and face velocity, both maxima and every output step, and in the volume accounting. Without rain, the solver uses none of the affected quantities.
- **With rain** (2.0 in at a uniform 1 in/hr, on an inline area-wide precipitation boundary added through RAS Commander), the effect is local:
  - Infiltration: 2,798.1 acre-ft native-compatible against 2,797.1 acre-ft corrected, a difference of −1.04 acre-ft (−0.037%). This is computed as gross rain minus the reported precipitation excess (1,602.02 against 1,603.06 acre-ft).
  - Maximum WSE and depth differ in 8,830 of 18,066 cells. The median difference is 0.0012 ft and the 99th percentile is 0.11 ft. 1,557 cells differ by more than 0.01 ft and 193 by more than 0.1 ft. The largest differences are +1.24 ft and −0.69 ft.
  - Time-series WSE and depth: 5,562 cells differ by more than 0.001 ft at some output step and 631 by more than 0.1 ft. The largest difference is 3.29 ft, at cell 17721 next to the Sayers Dam connection.
  - Maximum face velocity differs by more than 0.1 ft/s on 148 of 37,594 faces, and by up to 1.40 ft/s. In the time series, 535 faces differ by more than 0.1 ft/s at some step, and the largest difference is 8.4 ft/s.
  - The largest time-series differences are at cells that hit the 20-iteration limit in both runs (cells 13520, 13559 and 17721, at the dam), so solver sensitivity there amplifies them. The volume accounting error is −1.06 against −1.21 acre-ft (0.028% against 0.032%).

The D-4 correction therefore matters only when the plan uses infiltration or impervious parameters, which in practice means rain-on-grid. There it changes runoff volume by a few hundredths of a percent and changes local water levels by up to about a foot. Evidence: [solver-d4-composite-impact-701.json](../evidence/solver-d4-composite-impact-701.json) and [d4-composite-impact-summary-701.json](../evidence/d4-composite-impact-summary-701.json).

**Status at HEC.** Not listed in the HEC-RAS 7.0.2 Resolved Issues. Every Composite LC fixture of workstream U is unchanged between 7.0.1 and 7.0.2.

**Rust behaviour.**
- **Default (native, `CompositeMask::NativeStale { workers, processors }`):** reproduces the defect with each thread's mask carried across the cells the .NET `Parallel.For` schedule above hands it. This is computed in parallel: a block of cells starts from the union of the rasters of its thread's earlier cells, which equals the sequential mask.
  - `workers` is `--hecras-workers` (default 1, the limit RAS Commander's native recompute uses, with which every oracle was made). `processors` is `--hecras-processors` (default 8, the host of every oracle).
  - Every worker count is accepted. The rule equals every native run measured, 7.0.1 and 7.0.2, at limits 1 to 16.
  - History: until 2026-11-29 the default was one fresh mask per 4,000 cells, which failed on g01 at cells 68,000 and 68,001. From 2026-11-29 to 2026-12-01 it was one mask for the whole pass, with limits above 4 refused. The schedule rule gives that same one-mask result at limits 1 to 4 on every measured geometry.
  - The rule is measured on Bald Eagle geometries on one 8-CPU host. Native values may differ for another geometry or host, and the notice says so.
- **Notice.** When an area uses Composite LC and D-4 is not corrected, `all` prints one notice (id `hecras-composite-mask-worker-dependent`, with `areas`, `hecras_workers` and `hecras_processors`; text in the [README](../README.md#hec-ras-version-compatibility)). It says that:
- HEC-RAS's own values for the geometry depend on cell order, worker count and the host's processor count;
- the results assume the stated worker and processor counts;
- the rule was measured on three Bald Eagle geometries, so HEC-RAS's values for another geometry or host may differ.

It points to `--correct-composite-mask`.
- **Correction (`--correct-composite-mask`, `CompositeMask::Fresh`):** each cell starts from an empty mask, so the result is independent of order and thread count. It is recorded as `hecras-composite-mask-stale` with the 2D `areas` it changed. On Bald Eagle `clc` it changes 2,184 of 18,066 real cells' n, as above.

## D-5. Multiple Face Mann n: the polyline base table loses `LCMann` overrides

**Where.** the native routine, which builds the per-face breakpoint Manning's n profiles when `Multiple Face Mann n` is on. The profiles feed the Stage 3 face tables.

**Native behaviour.** With the Bald Eagle g09 `both` inputs, local-disk HEC-RAS applies the
`LCMann` base overrides by name in the MFN polyline pass, including when the calibration table
has extra rows. On H: the same producer and inputs can drop those overrides and fall back to the
land-cover layer's Manning's n. Calibration-region values and point/composite base values are
retained in the observed drop.

| Producer | Project drive | Calibration rows | MFN base overrides |
|---|---|---:|---|
| Mapper 7.0.1 and 7.0.2, archived `both` input | H: share | 21 | Dropped |
| Mapper 7.0.1 and 7.0.2, same archived input | I: local | 21 | Applied |
| Mapper 7.0.1, fresh H: geometry | H: share | 17 | Applied |
| Geometry preprocess 7.0.1, freshly authored geometry | H: share | 17 | Dropped |
| Geometry preprocess 7.0.1, freshly authored geometry | I: local | 17 | Applied |

The share drop changes 30,120 of 37,594 face roughness profiles on the historical `both` case.
For the receipts, run controls and bitwise comparisons, see the producer-location audit.

**Engine behaviour.** `MfnBaseOverrides::Applied` is the CLI and library default.
`--hecras-network-share-mfn-drop` switches to the raw layer values when the calibration row
count differs from the class count. The flag approximates the measured Mapper share behaviour.
The 17-row H: geometry preprocess also dropped the overrides, which this rule cannot reproduce.
The opt-in records changed areas under `hecras-network-share-face-mann-drop`. An MFN area with
mismatched row counts triggers notice `hecras-network-share-mfn-overrides`. The former
`--correct-face-mann-overrides` is a hidden no-op that prints a compatibility note.

## L-1. Long faces: integration race

**Mechanism.** Stage 3 switches to a parallel integration loop above 1,000 profile points.
Its workers add into shared rows without synchronization. The row areas and first moments
feed the centroid calculation, which interpolates the centroid station at 5% of the
maximum area in the final table. Variation in either quantity can move that station.

**Native evidence.** Two retained Vermilion 7.0.2 Mapper runs used the same staged input and
one managed worker each. They agree bitwise on 34 of 36 area datasets, including every
Stage 1 profile and the Stage 3 area-table row layout. They differ in both
`Faces Area Elevation Values` and `Faces Low Elevation Centroid` on the same six zero-based
faces: 47150, 233562, 241568, 244975, 246105 and 246133. Their profile counts are 1,301,
1,010, 1,034, 1,012, 1,042 and 1,017, respectively. The other two long faces, 224889
(1,053 points) and 245563 (1,026 points), agree across the repeats. For face 47150,
the centroid station is 1571.348388671875 ft in run 1 and 1571.2213134765625 ft in
run 2. The latter is bitwise equal to the delivered 6.4.1 centroid on that face.

The 7.0.1 EnDMC comparison with Rust differs on those six area tables and on five of
their centroids (all except 246133). The deterministic replay matches the delivered
6.4.1 area tables and centroids on all eight long faces. See
[Vermilion validation](validation.md#34-lwi-vermilion) and the
[6.4.1 comparison](../evidence/closure-t/l1-rust-vs-native.json).

**Rust behaviour.** Stage 3 integrates in segment order. Synthetic tests check area,
top width and wetted perimeter against a serial binary64 reference, and compare the
full face tables and centroids bitwise across thread counts. The
`hecras-long-face-integration-race` notice in the `all` JSON report and bundle manifest lists
every face above the threshold in `faces_by_area`, including faces that match a given run.
`--compare` reports raw parity counts. Profile comparisons include all faces. The area
tables and centroids of long faces use the serial qualification reference.

## N-1. Polygon modifications: control-point quadtree race

**Where.** the native routine (Stage 1) builds the TINs of a polygon layer's features in parallel. Each build queries the layer's shared control-point quadtree, which is created lazily and without a lock. A build can read a half-filled tree and triangulate its polygon from a subset of the control points. If two builds both create the tree, the insertions corrupt it and the computation aborts. A corrupted TIN is cached and reused by Stage 4, so the error reaches the face tables, the cell tables and the minimum elevations.

**Native evidence (workstream N, Scott AFB, 15 native 7.0.1 recomputes through `RasMap.recompute_property_tables`).** `Chan_mods` is the model's only polygon layer and has control points.
- 7 runs equal the workstream L oracle in every computed dataset.
- 2 runs completed with different values on faces and cells that cross `Chan_mods`:
  - 115 faces and 71 cells, up to 1.40 ft in `Faces Minimum Elevation` and 1.38 ft in `Cells Minimum Elevation`;
  - 10 faces and 8 cells.
  Every differing face sampled (10) crosses a `Chan_mods` feature (7, 8 or 9).
- 6 runs stopped in Stage 1 after 13–20 s and wrote no face or cell tables. RAS Commander rejected them, since the required 2D arrays were missing, and nothing was published. This matches the double-creation outcome.

It occurred both with RAS Commander's default 1-worker managed pool and with the default .NET pool. One single-core run (affinity 0x1) was correct. Per-run detail: `evidence/residuals-n/native-repeats/summary.json`. Workstream S added 4 default-pool runs: 3 equal the oracle and 1 stopped in Stage 1 after 21 s.

**Ground lines (workstream S, R-4).** The same unguarded tree serves the levee workers of the native routine. Muncie `q_1100_after` (one layer, 2 levees without stored profiles, 1,110 control points) was rebuilt and recomputed natively 3 times: 2 runs applied both levees (51 faces off bare terrain, identical hashes), and 1 applied none, like workstream P's oracle of the case. Each levee alone (25 and 26 faces) and both levees with 210 control points were fine. A levee whose control-point query comes back empty gets end elevation 0 and draws nothing, so the layer looks dropped. Rust is bitwise with every run that applied the levees (`evidence/faces-s/`).

**Rust behaviour.** Each polygon is triangulated from its complete control-point query, with no shared mutable tree. The result is bitwise equal to the 7 correct native runs and to the oracle. No native-compatible mode exists, because the corrupted native result is not reproducible.

## N-2. Stage 1 tile-piece order depends on thread scheduling

**Where.** the native routine computes each face's per-tile profile pieces in a `Parallel.ForEach` over the touched tiles. It appends each worker's pieces in `ThreadLocal.Values` order. The order is visible only where two pieces of one face hold unequal values at the same binary32 station, because the final unstable sort keeps the earlier one. Upper Guadalupe 3 has three such faces: 477200, 524293 and 567582.

**Native evidence (workstream N, Upper Guadalupe 3, 6 retained native 7.0.1 recomputes).**
- **RAS Commander's managed pool** (`COMPlus_ThreadPool_ForceMin/MaxWorkerThreads = 1`, as `recompute_property_tables` sets it): 2 of 2 runs equal the workstream L oracle in every dataset.
- **The default .NET pool:** 4 of 4 runs differ from that oracle in exactly one face each:
  - 524293 once (affinity 0x3);
  - 567582 twice (all cores; affinity 0x3);
  - 477200 once (affinity 0xC0).

  The differing face keeps the other copy of its tie point: one more profile point, `FacePoints Elevation` 1 ulp, face-area table up to 0.0093 ft², low-elevation centroid up to 1.1e-5 ft. No cell changes.

**Rust behaviour.** Pieces are appended in ascending tile index (workstream M). This equals every native run made with RAS Commander's managed pool, which produced all the oracles. Under the default pool, native picks a different subset of these ties on each run, so no rule can match it.

## N-3. Stitch-edge order uses a process-assigned type id

**Where.** Stage 4 (and the RAS Mapper export) sorts each source's stitch-TIN edges by `ValueType.GetHashCode` of the native segment type, into which the CLR XORs K(t) = t·711650207 + 2506965631 (mod 2^32). t is the runtime type id the process assigns to the native segment type. The order matters only for cells whose curve depends on it; Scott AFB has one, cell 7808.

**Native evidence.**
- **Scott AFB (workstream N).** Cell 7808 was bitwise equal to the oracle in all 9 completed recomputes (both pools, affinities 0x1–0xFF). The type id was therefore not seen to change between runs of that flow. 7808 alone only constrains t to 0–15, 32–47, … (2,048 of the 4,096 values below 4,096).
- **LWI Vermilion (workstream Q).** Six stitch-TIN cells depend on the edge order. Four of them (106323, 149088, 269708, 272827) are **not** reproduced with K(7), fast-map's value from a RAS Mapper *export* process. They differ by up to 10.5 ft³, through 1–4 sub-grid pixels of one stitch-TIN triangle pair. With t in {9, 10, 15, 27, 28, 40, …} (514 values below 4,096) all six are bitwise.
- **Every other oracle** (the K, L and J cases, Upper Guadalupe 3, ELC, Maurepas, Cummins) has no order-sensitive stitch-TIN cell, so it admits every t.
- **Thread scheduling.** Within the 1-worker flow that made the oracles, ties between equal hashes keep Rust's gathering order: reversing the ties breaks 3 Vermilion cells and 7808. Gathering the tile rows in the reverse order changes none of the seven cells. The per-tile-row worker order of is therefore not seen on these cells.
- **Repeat runs (workstream S, Scott AFB, RAS Commander's 1-worker pool).** Two default runs, one at affinity 0x3 (2 cores) and one with the `Chan_mods` layer removed all keep 7808 bitwise, each admitting the same t ∈ {0–15, 32–47} below 64 (`typeid_fit`). A further default run stopped in Stage 1 (N-1). No change of t was seen with the core count or the modification layer. 7808 only resolves bit 4, though, so a move within that set could not be seen. The rule stays empirical: one t per run, likely shared by one build and host flow.
- **FEMA eBFE San Gabriel `LBSG_505 g06` 3-TIFF mosaic (issue #1, 2026-12-05).** A 295,350-cell, 663,778-face 2D model paired with a 3-TIFF overlapping 10 ft HDEM mosaic (`Terrain.HDEM_1`/`HDEM_2`/`HDEM_3`, 203,468 stitch-TIN triangles) exercises N-3 at scale: 5,075 cells invoke a Stage 4 stitch TIN (3,621 `stitch_tin_masked_nodata`), of which 2,685 are order-sensitive across co-circular 10×10 ft seam squares.
  - Against a native HEC-RAS 7.0.1 `RasMap.recompute_property_tables` oracle on win-ref-a, default K(9) differs on 2,457 `Cells Volume Elevation` curves (8 `Cells Minimum Elevation` diffs up to 0.049 ft; curve `max |d_ztop| = 1.01 ft`, `max |dV| = 2,829 ft³`).
  - Passing `--stitch-tin-type-id 175` (`K(175) = 0x9484_5430`) matches 2,658 of 2,685 (99.0%) order-sensitive cells bitwise with native (reducing total differing `Cells Volume Elevation` curves from 2,457 to 39): `295,350 / 295,350` (100%) `Cells Minimum Elevation`, `295,350 / 295,350` (100%) `Cells Surface Area`, and `295,311 / 295,350` (99.987%) `Cells Volume Elevation` bitwise.
  - The remaining 39 cells at t = 175 (`0` min-elevation diffs, `max |d_ztop| = 0.0058 ft`, `max |dV| = 228 ft³`) all lie on vertical mosaic seam runs where 3 to 32 stitch edges share the exact same `A.X` hash (for example cell 197306: 30 edges across 2 distinct x-hashes, 15 per source; cells 197535, 197559, 197600 and 197868 all become bitwise at t = 175 through equal-hash tie permutations alone). On such vertical runs, native's per-source equal-hash gathering order also affects co-circular diagonal selection.
  - On the same oracle, the 6 Stage 1 faces (and 3 `FacePoints Elevation` 1-ULP differences) that appear under default `--sort introsort` are resolved to `663,778 / 663,778` (100% bitwise, 0 ULP) with `--sort legacy`, matching pythonnet's pre-4.5 `.NET` `List<T>.Sort`.
- **6.4.1.** The modeller's delivered 6.4.1 tables for the same Vermilion mesh (`lwi-ve-g01`) differ from the 7.0.1 oracle on 3 of the six cells (142576, 149088, 269708) and on 66 other cells. No t reproduces their six cells. So that version, or its process, orders or triangulates differently; this is not evidence about t alone.

**Rust behaviour.** `NATIVE_SEGMENT_HASH_MIX` = K(9) = 0x132F8B16 (`NATIVE_SEGMENT_HASH_TYPE_ID = 9`). t = 9 is the smallest value consistent with both original constraining oracles (257 values below 4,096 are; 9, 10 and 15 are the ones below 16, and no oracle tells them apart).
- It is a fitted value of an environment-dependent number, not a traced rule. Another host flow, .NET update or input can assign another t (as observed on `LBSG_505 g06`, where win-ref-a's process matched t = 175), and native then flips co-circular seam squares across a few pixels (up to ~1 ft across steep 10 ft banks along regular-grid multi-TIFF seams).
- `--stitch-tin-type-id <T>` on `ras-preprocess stage4` and `ras-preprocess all` (library: `ResampleOptions::with_stitch_type_id(t)`, `run_area_with`, `run_area_stages_1_and_4_with`) overrides t for diagnostic parity checks against a specific native oracle without changing the default K(9).
- The earlier K(7) was the export process's value and is kept only in a test, for reference.

## V-1. Ground-line systems: 7.0.1 skips the features after the first multi-member system (fixed in 7.0.2)

**Where.** Stage 1 face profiles of a ground-line terrain-modification layer (channels, levees) whose `System Name` field joins two or more features into a system. Stages 3 and 4 inherit the change through the face profiles and the face minima.

**What native 7.0.1 does.** It obstructs the face profiles with the layer's features in ID order only up to and including the first system with more than one member. The features after it that are not members of that system leave the face profiles on the unmodified terrain, although Stage 4 draws them into the cell rasters. On every affected face, the 7.0.1 profile is byte-identical to the unmodified base terrain's.

**What native 7.0.2 does.** It obstructs the face profiles with every feature of the layer. HEC's HEC-RAS 7.0.2 Resolved Issues lists the fix as "Line Terrain Modifications Not Applying Profile In Multiple Systems": "Line" type modifications sometimes did not apply the correct profile when cutting a profile from a profile line or for face property tables, when the "System Name" column is used.

**Evidence.** On all 7 controlled cases with multi-member systems (l1, l1b, l1bt, l1t, l2, l2t, l3t), native 7.0.2 differs from 7.0.1 deterministically (3 runs per case, identical) in 9 of the 2D datasets: face profiles, face tables, face minima, low centroids, face-point elevations, cell volume tables and cell minima. Up to 206 faces per case change, with minimum elevations up to 7.49 ft apart; cells change by at most 0.036 ft. No qualified real model has a `System Name` field in any modification layer.

**Rust behaviour.** The engine follows the 7.0.2 fix: every ground-line feature obstructs the face profiles. There is no 7.0.1 mode (maintainer decision, 2026-11-29). This is an exception to the policy above: the native-compatible mode is omitted because HEC itself fixed the defect in 7.0.2. The engine is bitwise against native 7.0.2 on the 5 cases then runnable, in all 12 bundle datasets; l1 and l1t, then refused for a rotated ellipse (an unrelated form), are bitwise against 7.0.2 since workstream W. The fix has no effect without a multi-member system, and the real models are unchanged (workstream V).

**User notice.** When a geometry has a ground-line feature that 7.0.1 would have skipped, `stage1` and `all` print a notice (id `hecras-7.0.1-groundline-system-name`) to stderr and record it, with the affected layer names, in the JSON report's and `manifest.json`'s `notices` array. The notice states that results match HEC-RAS 7.0.2 and can differ from 7.0.1 output for those layers, and links HEC's [HEC-RAS 7.0.2 Resolved Issues](https://www.hec.usace.army.mil/confluence/rasdocs/rasrn/7.0.2/resolved-issues) page (the issue has no anchor of its own). See [HEC-RAS version compatibility](../README.md#hec-ras-version-compatibility).

**History.** Commits `ccca8b3` and `059d1d9` briefly offered `--target-ras-version 7.0.1|7.0.2`. Under it the 7.0.1 rule was bitwise against native 7.0.1 on the same 5 cases; that evidence is kept in workstream V and `scripts/groundline_v/evidence/`. The option was then removed.

## W-1. Rotated ellipses: the face crossing is taken in the rotated frame (unfixed in 7.0.1 and 7.0.2)

**Where.** Stage 1 face profiles (the native routine, the native routine) of an ellipse modification (`Type = Circle`) with `RadiusX != RadiusY` and a non-zero `AngleRotation`. Stages 3 and 4 inherit it through the face profiles and face minima. Stage 4's own cell evaluation uses a correct point-in-ellipse test and is not affected. ("Rotated Ellipse / Circle, Stage 1", prose only).

**What native does.** For each face segment it extends the segment, rotates it by +angle about the ellipse centre with GDI+ `Matrix.RotateAt` (binary32, round toward negative infinity) into the ellipse's axis frame, and solves the quadratic there. It keeps the root point **in that rotated frame**: the code that rotates it back is computed and discarded. It then takes that point's fraction along the **unrotated** face segment. The station is therefore that of the projection of c + R(Q − c), where Q is the true crossing point and R the rotation, not of Q. In effect the face is crossed with the ellipse rotated a second time about its centre. Two consequences follow:
- interval ends move along the face, by up to the ellipse's size;
- the interval state machine has no containment re-test, so a root that lands in (0, 1) on a face the ellipse does not reach opens or closes an interval there. The candidate filter is the box of the rotated circumscribing rectangle, wider than the ellipse's own, so such faces are tested.

**Worked example**. Centre (1000.5, 2000.25), radii 30 × 10, angle 30 degrees, one face segment (980, 1990)–(1030, 2015), length 55.9017 ft, starting outside. Native 7.0.1 and 7.0.2 give the interval [12.784620396649006, 33.054773142096685]. The true chord is [11.2167, 34.6227]: native is about 1.57 ft short at each end. At state-plane coordinates (Example B, centre (1234567.5, 876543.25)) native gives [12.745587471748802, 32.982002668121893].

**Native evidence (workstream W, HEC-RAS 7.0.2).** On five controlled Muncie g02 cases (l1, l1t and the new w_rot, w_edge, w_multi: 23 distinct rotated non-circular ellipses, angles from -300 to 405 degrees including 0.01, 0.033 and 180, radii ratios 2 to 10), the engine's native rule is bitwise with native 7.0.2 in every compared 2D table. w_rot face 848 shows the second consequence: a face entirely outside its nearest ellipse (and outside that ellipse's bounding box) gets the interval [38.43496, end] in native. Under the correction the five cases change on 161, 118, 120, 37 and 37 faces respectively (workstream W).

**Status at HEC.** Not listed in the HEC-RAS 7.0.2 Resolved Issues; 7.0.1 and 7.0.2 are identical on this path.

**Rust behaviour.**
- **Default (native):** the defect is copied, including GDI+'s round-toward-negative binary32 arithmetic (emulated in software, `mods::gdip`), its floored sine and cosine and near-axis snap, the discarded rotate-back, the stale `item`, the t2-first preference when open, unsorted and reversed intervals. A zero binary32 discriminant (a float tangent) is an error, because native throws there and writes no tables.
- **Correction (`--correct-rotated-ellipse-crossings`, `EllipseCrossingRule::Corrected`):** for rotated non-circular ellipses only, Stage 1 uses the true crossings of the face polyline with the ellipse, in binary64, with intervals consistent with the point-in-ellipse test at the face start. On Example A it gives the true chord. Circles and unrotated ellipses are unchanged. A tangent touch is no crossing, so the correction never refuses.

## Phase 2 terrain-modification defects (7.0.1 and 7.0.2, copied by default)

Verified live against native HEC-RAS 7.0.1 and 7.0.2 on `Chippewa_2D` (all copied by default for bitwise parity; no opt-in correction flags yet):

- **Multi-part polygon flattening (TIN and Clipper buffer).** `PolygonElevationModificationLayer::ComputeDevTin` flattens all parts through `MakePolylineZFromProfile` (dropping `part[p][0]` for `p >= 1`) and wraps them in the single-part `new Polygon(V_5)` constructor before triangulation, bridging disjoint islands and filling interior holes. In Stage 1, `GeoProcessing::BufferPolygon` likewise flattens all parts into one `ClipperOffset.AddPath` call (`ConvertSimplePolygonToClipperPoints`), producing a `2e-5` ft buffered bridge strip connecting disjoint parts (observed on `Chippewa_2D` face 327 in `Polygons_MultiPart`). Multi-part polygons with `Use ShapeFile Z Elevations = 1` throw `IndexOutOfRangeException` in native and stay refused.
- **Pier dual-ellipse-cap raster rotation reuse & semi-ellipse face crossings.** In `PierElevationModificationLayer::ObstructRaster`, when both `TopCap` and `BottomCap` are ellipses and `TopCap` overlaps the raster tile, native rotates cell centers once around `TopCap.Center` via `SmartRotatePoints` and reuses those rotated coordinates for `BottomCap.ContainsRotatedPt` (`rot_y <= BottomCap.Center.Y`), shifting the bottom half-plane cut line when `cos(angle) < 0` (exercised by the `135°` pier in `Piers_FaceCross`). In Stage 1, `Ellipse::IntersectsSegment` ignores `_ellipseSection` and `Pier::GetContainedSubsegments` queries both caps without checking cap `MBROverlaps`.
- **Tree repeated `RootWad` profile obstruction, `Add` zeroing, and bounding-box / point mismatches.**
  - Inside `TreeElevationModificationLayer::ObstructProfiles`, for every face that hits a `Tree`, native calls `tree.RootWad.ObstructProfiles` across *all* polylines. Under `Add`, a face crossing the root wad receives `RootWad` `K` times (once per hitting face) on top of `Tree`'s own obstruction.
  - Under `Add`, both `ObstructRaster` and `ObstructProfiles` overwrite `Elevation Value` with `0.0f` *before* checking `Single.IsNaN(val)` and then add `TrunkDiameter` unconditionally (for all merge modes), so `Add` with `NaN` still obstructs terrain and faces.
  - `TreeFeature::GetUnrotatedBoundingBox` positions the unrotated root-wad proxy at `LowerMidside.Y - rootWad.Width / 2.0` rather than `Height / 2.0` (verified when `RootWadThickness > RootWadDiameter`).
  - `TreeElevationModificationLayer::ObstructPoints` does not zero `val` for `Add`, does not add `TrunkDiameter`, and offsets `RootWad` by `RootWad.Width / 2.0` instead of `(RootWadDiameter - TrunkDiameter) / 2.0`.
- **Triangle unrotated `DistanceToPoint`.** `Triangle::Initialize` builds its edge segments from unrotated vertices, so the `1e-5` start-point nudge in `GetContainedSubsegments` measures distance against the unrotated triangle.

## D-1, D-2, D-3

These are described in —
- **D-1:** affects only the currency check; it is handled under P1.5.
- **D-2:** native Green-Ampt rejects layers that lack the two "optional" parameters, `Residual Soil Water Content` and `Pore Size Distribution Index`: the Green-Ampt branch re-tests the SCS type, so its optional list is never applied. It is not listed in the HEC-RAS 7.0.2 Resolved Issues.
  - **Decision (workstream R2, under the standing rule):** copied by default. The engine fails as HEC-RAS does, and its error now names the flag.
  - Opt-in correction `--correct-green-ampt-optional` (`Stage2Options::correct_green_ampt_optional`): treats the two as optional, as SCS's `Minimum Infiltration Rate` is, writing -9999 where they lack a value. It is recorded as `hecras-green-ampt-optional-mandatory` (`areas`) when it changes the result, that is, where HEC-RAS would have failed.
  - There is no native output to compare the corrected tables against.
  - Test `green_ampt_optional_correction` (a local work folder).
- **D-3:** inconsistent region priority between the point, raster and polyline paths (lowest FID wins in the first two, highest in the third). It shows up only with overlapping calibration regions.
  - **Decision (R2):** closed as copied. The engine follows each path's own native order.
  - No correction flag is offered, because there is no single intended order to correct to.
  - The polyline path with overlapping regions still has no fixture.

## Related native behaviours (not defects)

- **Infiltration and percent-impervious calibration (workstream P, LWI Vermilion).** The 1000 (infiltration) and 0 (percent impervious) values native writes on 205,623 and 81,025 Vermilion cells are not placeholders or a defect. They are the model's own calibration: `Geometry/Infiltration` and `Geometry/Percent Impervious` hold region polygons (`Barren Land`, `VE_CoupledInflows`) whose `Variables/<parameter>` rows set 1000 or 0 per class, with -9999 meaning "no override", plus per-class `Base Overrides`. Rust ignored these tables until workstream P and now applies them. A 0 is a valid percent-impervious override. No corrected-mode option is proposed: the values are the modeller's input.
- **Layer association fallback (workstream P, Chippewa_2D).** When a geometry's `<Association> Filename` does not exist, native 7.0.1 reads the file of the same name in `External Dependencies` beside the geometry HDF. It does not use the `.rasmap`, the project folder or `Land Classification`, and otherwise writes no tables. The referenced path wins when both exist. Rust does the same.
- The Cummins SI geometry was computed with the US Customary conveyance constant 1.486. This should be confirmed against a GUI recompute (implementation-plan.md, P1.3 status).
- On Weise, the RasMapper recompute path and the plan-compute path produce different face-profile endpoints, by up to 4.9e-6 m (status/workstream-a.md).

## D-7. Extra flagged edges after a containment TIN edge split

When the Stage 2 containment TIN splits a flagged edge, native's edge lookup marks all four
edges incident to the split vertex. The engine reproduces those flags by default. Use
`--correct-split-spokes` to flag only the two halves of the original edge. The default reproduces
the native Vermilion infiltration parameters, including cell 68803.
[R2b comparison](../evidence/residuals-r2b/fullcmp-ve-r2b.json)

## D-8. Composite LC omits a GeoTIFF tile at a narrow overlap

Native can omit the final tile row or column when it compares the partial-pixel range to a
map-unit epsilon. The omitted pixels contribute as NoData. The engine reproduces this behavior
in the Composite LC pass. Use `--correct-tiff-tile-drop` to read every overlapping GeoTIFF
tile. The default resolves differences in 60 Manning's n values, 65 curve numbers,
57 initial abstraction ratios, 16 percent-impervious values and eight cell classes in the
Bald Eagle g09 fixture with 120 ft land cover. [R2b comparison](../evidence/residuals-r2b/fullcmp-lc120-r2b.json)

## Open items

1. ~~Solver comparison for D-4.~~ Done on Bald Eagle `clc` p03 (2026-11-23; see D-4, Effect on models). Without rain the results are bitwise identical. With 2 in of rain, infiltration changes by −0.037% and maximum WSE changes by up to 1.24 ft (193 cells over 0.1 ft). Remaining: repeat with a real design-storm or rain-on-grid plan, and with Green-Ampt or Deficit & Constant layers, which may also act on ponded water without rain (not tested).
2. ~~Confirm D-4 scheduling dependence natively.~~ **Rule found (R2, 2026-12-01):** the .NET `Parallel.For` schedule, bitwise with every native run at limits 1 to 16 on `clc`, g01 and g02 (see D-4). Remaining: a host with another processor count, and a model that is not Bald Eagle. Earlier notes: Confirmed on Bald Eagle `clc` (2026-11-23): limit 8 differs from limits 1, 2 and 4 in one cell (see D-4). Partition study (2026-11-29, see D-4): limits 1 to 4 equal one mask for the whole pass on `clc` and on g01 with Composite LC (87,039 cells); limits 5 to 8 start a second mask at cell 10,000 on `clc`; 16 differs again. Remaining: the rule above 4 workers and its dependence on the processor count, and a model that is not Bald Eagle (Cummins with Composite LC at 1, 4 and 8 workers).
3. ~~Decide D-2 and D-3.~~ Decided in R2 (see D-1, D-2, D-3).
4. ~~Polygon containment near a ring's closure.~~ D-7 resolves the remaining Vermilion infiltration cell, 68803.
5. ~~**Levee control points at a feature end.**~~ **Closed in R2:** ELC face 49594 came from the equal-station merge action, not from the control points. Earlier note, workstream P (resolved by workstream R except ELC face 49594): Workstream T compared native the native routine for the feature with Rust's ribbon TIN: identical (379 points, 594 triangles, every z). The remaining 0.029 ft is in the splice: native leaves the levee at a base vertex where it is 0.0286 ft above the base.
6. ~~Composite LC with land cover coarser than the cells.~~ D-8 resolves the tile-edge differences in the Bald Eagle 120 ft test.

## P1. Pipe-network defects in 7.0.2

The candidate reproduces the default rules below; with no correction flag its pipe products are bitwise against native 7.0.2 (P1 records the one open display-ring residual). Each correction flag records its ID and affected networks in the report `corrections`, the pipe bundle manifest and, after `scripts/pipe_networks/write_back.py`, the root `ras-commander Corrections` attribute. Pipe networks, conduits, nodes and (inside a pipe geometry) pump stations are in `scope::QUALIFIED` for HEC-RAS 7.0.2 only. See P1.

| ID | Defect | Default candidate behavior | Opt-in correction |
|---|---|---|---|
| P1-1 | Conspan Arch adds the authored rise to the top of the arch | Retain the added height. Refuse span 20, the affected interpolated spans and point-count mismatches where native fails to write geometry. | `--correct-conspan-height` (ID `hecras-conspan-height`) treats the authored rise as total height. It adds walls to taller sections and scales the arch down for shorter sections. Failure spans still produce an error. |
| P1-2 | The shape validator rejects Pipe Arch | Refuse the conduit with its name and the native validation reason. | Native writes no pipe table and the permitted study lacks a verified corrected profile, so there is no correction. |
| P1-3 | A junction box shifts its upstream link volume curve from the face invert | Shift from the face invert. | `--correct-junction-invert` (ID `hecras-pipe-junction-invert`) shifts from the lower invert of the segment. |
| P1-4 | Link-cell table reuse ignores the actual cell drop | Reuse the first curve keyed by shape, whole-conduit drop over cell length and cell length. | `--correct-link-drop` (ID `hecras-pipe-link-drop`) includes the actual cell drop in the key. |
| P1-5 | A culvert-opening node contains an extra full conduit volume | Include the full-length station-zero boundary contribution. | `--correct-culvert-volume` (ID `hecras-pipe-culvert-volume`) removes the boundary contribution. |
| P1-6 | The 7.0.1 reader ignores explicit packed face-list offsets | 7.0.2 implements the offset seek. The candidate builds contiguous lists from authored topology. | Follow 7.0.2. No compatibility flag. |
| P1-7 | A node's surface connection is decided twice, from different data. The mesh (end radius, effective offset, face stations, extra horizontal faces) uses the **stored** `Node Type` and samples no terrain. The volume tables use node attributes refreshed in memory from a terrain sample with the modifications applied (rounded to 0.01, ties to even), and 7.0.2 never writes that refresh back to the geometry. When the stored type is stale, the two disagree: a terrain modification that moves a node across its crown (`node-modified-outfall`: stored `Start`, refreshed `Culvert Opening`), or a geometry edited outside RAS Mapper. Revised 2026-12-01 from the third-pass study, which replaces the earlier two-sample description (that one matched the four node fixtures only because their stored types agree with the unmodified terrain). | Copy: mesh from the stored `Node Type`; tables from the refreshed type, terrain elevation and depth; stored attributes unchanged. | `--correct-node-terrain-mods` (ID `hecras-pipe-node-terrain-mods`) builds the mesh from the refreshed type too. On `node-modified-outfall` it changes `Faces Conduit ID and Stations` and the dependent tables. |

## B1 bridge tables

### B-1. Regime-transition end rule: the new point keeps a stale method code (unfixed in 7.0.2)

The regime-transition routine may end with one extra solve at
Q[i] + G. Native writes that point's flow and
headwater but not its method code: the point keeps whatever code slot
i + 1 held before. On `beaver-slope-2` curve 37 the new 10,287.1182 point
solves as method 4 (pressure plus weir) but is stored with code 7,
inherited from the dropped 10,181.0654. The codes are not written to the
property table, but the native routines read
them. A stale non-pressure code on a pressure point, or the reverse, can
therefore change a stored headwater.

- **Rust default: native** (copied).
- **Correction:** `bridge-htab --correct-transition-method-code`
  (`BridgeSolver::correct_transition_codes = true`) stores the call's own
  code.
- On the six Beaver variants the correction changes no stored value:
  the inherited code and the solved code are both pressure codes there.
- **Re-checked against.** The
  complete answer is bitwise on all 15 `beaver-slope-2` transitions. It
  states the rule outright: M[i + 1] is not written, and the new point
  keeps whatever code slot i + 1 held (on curve 37, code 7 from the dropped
  10,181.0654 for a method-4 solve). B-1 therefore stands.
  Test `transition_method_code_correction_is_neutral_on_beaver` runs both
  modes on all six variants:
  - the correction changes one curve's method code on five of them (none
    on `beaver-momentum`);
  - every stored curve is bit-identical in the two modes.

Bridges are outside `scope::QUALIFIED`, so no `corrections` record or HDF
attribute is written for B-1 yet. That plumbing follows when bridge tables
are written back.

The lo-side insert of the same end rule writes m_L to slot i − 1 and leaves
slot i with slot i − 1's old code. Both codes are non-pressure whenever the
rule runs, so the native routines see the same result. This is recorded as a
convention, not a defect.

### Conventions

Two native readings came from comparison: a zero authored bridge coefficient
pair inherits the upstream approach coefficients, and bridge faces keep the
approach bank stations. They are conventions, not defects. A WSPRO-only
variant of Bridge Hydraulics, made with `GeomBridge.set_hydraulic_methods`,
failed native preprocessing in 2 s; that is an input gap, not a defect. See
B1 status.

## D1 cross-section table conventions

Native 7.0.2 stores Alpha and Beta as 1 on the dry invert row and on the
first evaluated row. D1 classifies these as table initialization conventions
and reproduces them in the cross-section kernel. The repeated binary32
elevation grid makes the stored row count sensitive to rounding near its upper
endpoint. D1 treats the authored count as a grid extent input.

West Fork also exercises an effective start at `ZMN + 0.05 ft` when the
authored start is at or below `ZMN`. The native packed tables can omit small
effective-flow values while retaining gross area, width and their contribution
to Alpha and Beta. D1 records these storage and initialization rules as table
conventions.

Native 7.0.2 computes Manning conveyance and composite roughness with a
CPU-dispatched binary32 power. AVX2/FMA hosts and older or masked hosts can
store tables that differ by one binary32 step. D1 classifies this as a native
platform dependence, not a defect. The kernel follows the host by default and
can pin either class (`--power-body`).

A pilot-channel section stores, from
row 2 on, the values evaluated at the elevation of the row before: the
elevation column runs one step ahead of the evaluation waters (pilot top, then
the grid). The slot rule does not explain this, so D1 treats it as a probable
native defect. The engine copies it, which is bitwise on Canal's 66 pilot
sections. The library's `PilotLag::Corrected` evaluates each row at its own
elevation; it has no CLI flag or `corrections` record yet (maintainer
question in the D1 status).

The structure free-flow example with `HTAB FF Points` equal to 50 and 51 stored
rows is a separate output convention. The last row extends the curve to
1.01 times the maximum flow. The packed Info count controls reads. D1 adds no
correction flag for these conventions. See the
D1 qualification record.

## 1D storage areas, structures and connectivity (workstream S2)

No native defect was found in the storage-area polygon areas or the compiled solver connectivity (Node Info, NODE2ICS, IBC_CON, Reach Connections, Skyline, NSAC, NSACON) of HEC-RAS 7.0.2 on the S2 fixtures, so no correction flag is added. Two native behaviours are reproduced as they are, not as defects: pump-station nodes carry a blank Type string (pump stations in 1D geometries stay refused; only pumps in a 7.0.2 pipe geometry are qualified), and a lateral structure with culverts writes an empty Structures/Property Tables group. See the S2 status.

At integration (`feat/integration-1d-pipes`, 2026-12-01) the S2 refusal of sections whose banks stand on vertical end walls was removed: D1 round 5 reproduces native there (the `.x##` text start and the missing overbank-storage marker), so HagerLatWeir g02 is bitwise and written. No correction flag is involved. The S1 2D-structure tables (`structures`) record no native defect; the skew candidate has no fixture (S1).

## C1 culvert trigonometry (native emulation, not a defect)

The 7.0.2 culvert shape routines
call CPU-dispatched math wrappers for sin, cos, asin and acos.
On AVX2/FMA hosts these are not correctly rounded: about 1.6 % of sin and
cos results in [-1.6, 1.6] and about 0.01 % of asin results are one binary32
step from the correctly rounded value. A single such cos moves a circle area
by 4 ulps through the cancelling segment sum
, which changes stored culvert tables. C1 emulates the native bodies
 as a native
platform detail, like the binary32 power above. The legacy SSE bodies used on
hosts without AVX2/FMA were not decoded. No correction flag is offered.

## C1 culvert inlet coefficients

HEC-RAS 7.0.2 uses the following coefficients where its inlet table differs
from HDS-5. The default uses the native value in each row. The correction
flag for that row substitutes the HDS-5 value independently of the other
flags.

| Chart | Scale | Coefficient | Native | HDS-5 | Flag |
| ---: | ---: | --- | ---: | ---: | --- |
| 1 | 2 | K | 0.0078 | 0.0018 | `--correct-culvert-chart-1-scale-2` |
| 11 | 1 | Y | 0.68 | 0.73 | `--correct-culvert-chart-11-scale-1` |
| 11 | 3 | Y | 0.73 | 0.68 | `--correct-culvert-chart-11-scale-3` |
| 13 | 3 | Y | 0.897 | 0.887 | `--correct-culvert-chart-13-scale-3` |
| 58 | 1 | c | 0.0466 | 0.0446 | `--correct-culvert-chart-58-scale-1` |
| 59 | 1 | c | 0.0466 | 0.0446 | `--correct-culvert-chart-59-scale-1` |

The comparison command reports selected rows used in its hydraulic replay in
`corrections`, with the affected structure names. Structure write-back is
pending full family-of-curves generation and validation. The qualification
status and native evidence are in C1.
[HDS-5, Table A.1](https://www.fhwa.dot.gov/engineering/hydraulics/pubs/12026/hif12026.pdf#page=197).

## C1 culvert full-flow friction gravity

The full-barrel friction loss of HEC-RAS 7.0.2 multiplies by the
read-only literal 29.1672573, which is 2g / k^2 with
g = 32.2. Velocity heads in the same routine use the runtime 2g = 64.348
(g = 32.174) and normal depth uses the runtime k = 1.48592, so a full barrel
mixes the two gravity values (about 0.08 % in the friction loss). The
partial-flow friction slope literal 2.20795488 is k^2 and is consistent.
Source: the December 1 culvert study, section 6.4.

The default copies the literal. `--correct-culvert-full-flow-gravity`
substitutes 2g / k^2 with the runtime constants (29.1436). The comparison
command lists it in `corrections` with the affected structures; the
`ras-commander Corrections` HDF attribute will carry it once culvert tables
are written back. SI culvert models are not qualified: the literal cannot
follow a change of units.

## C1 culvert roadway bracket update

In the culvert/roadway bracket routine of HEC-RAS 7.0.2,
branch B3 (the 0.67 weir point after an update that returned -1) calls the
bracket update with two arguments swapped: the weir-discharge
scratch is passed where the energy lower bound belongs, and the energy lower
bound where the weir discharge belongs. That call therefore never raises the
energy lower bound, and the max with an energy overwrites the scratch weir
discharge. In Culvert Hydraulics the swap never changed a result, because the
culvert energy was below the lower bound every time the branch ran.
Source: the December 1 culvert study, section 18.7.

The default copies the swap. `--correct-culvert-roadway-bracket-update`
passes the energy lower bound. The comparison command lists it in
`corrections`, and written structure tables record it in the
`ras-commander Corrections` HDF attribute.

## C1 culvert group split ignores barrel counts

The group solver of HEC-RAS 7.0.2 starts from an initial split
 that weights the wet groups by the group estimate. That
routine returns per-barrel capacities and areas and never multiplies by the
barrel count, so a group with more barrels receives the same initial share as
one barrel of the same shape: with four 3 x 5 boxes and two 6 ft circles the
split is still 316.671 : 556.802 and the four-box group gets 36.25 % of the
flow. Only the starting point of the energy-balance iteration changes, but
where that iteration stops within its 0.03 ft spread depends on it.
Source: the December 1 culvert study, section 21.3 (5,693 two-group splits
replayed with the count-free rule).

The default copies the count-free split (`culvert::initial_split`).
`--correct-culvert-group-split-barrel-count` multiplies each weight by the
barrel count. The native group iteration that follows the split
is not yet implemented, so multi-group culvert tables are not
written; the flag is recorded in `corrections` for those structures.
