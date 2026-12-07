# Task plan and roadmap

Implement a deterministic Rust preprocessor for 2D hydraulic property tables by replacing HEC-RAS's four native stages incrementally at their HDF data boundaries, built on the CLB fork of `terrio` (`CLB-Engineering-Corporation/terrio`, local a local work folder). Use HEC-RAS 7.0.1 as the first compatibility target and retain 6.6 as the next target for ras-agent. The native worker sweep measured a throughput opportunity, but its long-face diagnostic produced different face curves even at a one-worker cap. Use native runs for compatibility evidence and solver handoff. See Implementation Plan, [Stage Profiling Report](stage-profiling.md), and [Worker sweep and HDF evidence](native-worker-sweep.md).

## A. Establish stage oracles and timing

1. **A1. Freeze and verify archived references.** Start with the Weise, Ether Hollow, Bald Eagle and Cummins manifests. Check every retained file and comparison digest before using it. Record which optional products each fixture exercises. The catalog marks which cases have historical output and which acceptance criteria remain.
2. **A2. Isolate native writers.** On disposable copies, capture authored geometry and compiled topology, then capture immediately after the Mapper 2D property-table operation and again after solver geometry preparation. Preserve all outputs and launch identities. For version-specific gaps in the API, extend the RAS Commander route after review. Capture native logs, all packed arrays and required cache attributes before comparing files.
3. **A3. Test native repeatability.** Run the same single-worker setting at least three times on the exact input for each selected build. Compare dataset bits and canonical stable attributes. Report timestamp/layout variation independently. If same-build repeats vary, first find the smallest mismatching cell/face and describe the reduction or ordering mechanism before selecting an equality claim.
4. **A4. Build the benchmark harness.** Collect wall time, CPU time and utilization by process, peak private bytes, read/write bytes, tile/decode metrics where available, and per-stage timings. Measure local NVMe and typical campaign storage separately. Define cold/warm cache states explicitly and randomize repeat order. Include a mixed-size campaign and report throughput, p50/p95 latency, high-water RSS, retries and queue wait. Report medians and ranges over at least three valid repeats.

## B. Native benchmark and interim campaign throughput

1. **B1. Sweep managed worker limits.** On an isolated host, compare 1, 2, 4, 8 and inherited defaults within the actual CPU budget. Run both the full geometry-only route and an instrumented property-table worker. Higher thread limits are a hypothesis. Observe active threads and phase-specific CPU time. Keep output bitwise parity as an admission gate.
2. **B2. Benchmark independent process concurrency.** Sweep 1, 2, 4 and 8 concurrent models or smaller counts when CPU, RAM or storage requires. Use one writer per output, per-job RAM reservations, memory and I/O backpressure, deadline, cancellation and retry receipts. Establish total tables/s and models/hour versus the single-job baseline. Separate concurrent cold opens from shared cache warm runs.
3. **B3. Eliminate redundant work.** Profile terrain localization and redundant preprocessing for unchanged inputs. Prototype content-keyed cache lookup, deterministic resumability, no-op hits and data-local scheduling. Exercise changed roughness, one altered breakline and a terrain mod to confirm cache invalidation.
4. **B4. Record the native reference limits.** The 7.0.1 worker sweep is complete. Keep additional native process scheduling as an optional throughput study for the existing workflow. Carry timing and output evidence into the Rust acceptance benchmarks. A 2× property-pass speedup on large fixtures at equal CPU allocation remains a proposed benchmark target.

## C. Implement the 2D hydraulic-table kernel in Rust

1. **C1. Reproduce face hydraulics from stored profiles.** Feed Rust the station–elevation rows already retained in the 7.0.1 Ether Hollow geometry HDF. Start with its constant-roughness faces. Produce typed per-face hydraulic rows, minimum elevation, low-elevation centroid and packed offsets. Compare every output bit on repeatable short-profile faces, then check Rust repeatability across worker counts. Use the long-profile diagnostic for regression testing and establish a controlled serial reference or analytic cases before making a long-profile native parity claim.
2. **C2. Bind topology and sample terrain.** Use existing RAS HDF readers and a bounded fast-map/Terrio sampler. Reproduce face sampling locations, interpolation, boundary polyline stationing, simplification and face-point elevations. Compare native profiles before curve construction. Qualify seams, nodata and modified terrain per case, with source-priority and sample diagnostics.
3. **C3. Reproduce cell hydraulic curves.** Start on repeatable constant-roughness cells in Ether Hollow. Capture intermediate terrain samples, elevation knots, wet areas, unreduced elevation–volume curves and final packed data. Preserve native tolerance decisions, ghost-row handling and the influence of neighboring face minima. Add Bald Eagle classification and calibration coverage after the constant-roughness slice.
4. **C4. Implement deterministic parallel packing and HDF handoff.** Partition by fixed logical IDs and bound memory. Merge by ID, compute packed offsets with overflow checks, preserve ownership of vendor metadata, and stage output with a single writer. Compare stable dataset and attribute bits against the oracle before a native solver accepts a candidate. Time candidate and native with equivalent input staging and cache conditions.
5. **C5. Expand coverage by fixture.** Add terrain modifications, multi-source seams, alternate CRS/units, ghost-cell and perimeter edge cases, and relevant boundary/reference mappings. Provide an explicit native fallback or an unsupported result for options outside the qualified matrix.

## D. Integrate into ras-agent and qualify campaigns

1. **D1. Publish a small job contract inside RAS Commander.** Keep the working default and expose acceleration as opt-in. Use capability receipts for version, options and fallback. Pass through immutable mesh and terrain identities and the campaign resource budget.
2. **D2. Run a greenfield watershed campaign.** Qualify the Cummins geometry-only job, then a version-pinned fully defined 2D example with native hydraulic acceptance. Add a representative multi-watershed BLE workload before a state deployment.
3. **D3. Validate restart and deployment.** Induce interrupted reads, cancelled writes, memory budget rejection, stalled native children and duplicate submissions. Verify bounded retries, diagnostic retention, unchanged source files and isolated failure. Measure staging and data movement on campaign storage. Pilot on a state subset before drawing continental-scale conclusions.

C1 starts from the captured 7.0.1 profiles. Continue A2 and A3 where a Rust acceptance claim needs a more controlled native oracle. C4 and C5 gate production integration. D2 and D3 gate supported use at scale.

## E. Deferred: iGPU and SIMD acceleration (after equivalence complete)

**Status:** Deferred by direction. Do not start or allocate an implementation slot until all feature-equivalence work is complete.

Workstream I (`docs/status/workstream-i.md`) established that roughly 70% of Cummins 1 m runtime (59.9 s at 8 threads on a physical `i7-11700K` host) is spent in Stage 4 per-cell compute rather than tile decoding. Design notes live in `feature_dev_notes/igpu_and_simd_acceleration/` (`README.md`, `ARCHITECTURE_AND_ROOFLINE.md`, `ROADMAP.md`) and define two candidate tiers to assess once equivalence closes:

1. **E1. Tier 1 — Strict bitwise SIMD (0 ULP, default-eligible after review).** Vectorize `resample`, `cell_volume`, and Stage 3 kernels using AVX-512 (projected ~24–32 s on Cummins 1 m).
   - Must preserve **0-ULP bitwise parity** against the full stock and corpus ledger with **zero regressions**.
   - Must include a runtime CPU-dispatch fallback for processors without AVX-512.
2. **E2. Tier 2 — Opt-in fast GPU (`--fast-gpu`, non-bitwise).** Workgroup-per-cell WGSL compute with a workgroup shared-SRAM 256-bin histogram, pipelined with CPU tile decode.
   - **Opt-in only, never default**, and clearly marked in outputs and receipts in the same manner as unqualified features.
   - Its hydraulic equivalence claim must be explicitly measured and stated (L2), and it must **refuse** inputs outside its qualified matrix.

**Mandatory qualification constraints for E1 and E2:**
- **Timing discipline:** No timing claims from virtual machines. All benchmarks must run on physical hosts and record the exact hardware identity.
- **Review gate:** Any numerics or default-behavior changes require a formal review package and Coordinator approval before merge.

## SI storage-area associations

Contributions are welcome through a pull request to this library. The HEC-RAS
6.6 and 7.0 example archives contain no SI 1D geometry with storage areas.
Provide a native Windows 7.0.2 SI witness based on HEC example data. The witness
must preserve the pinned topology with zero mesh regeneration, match every
emitted storage-area association dataset bitwise, and introduce zero
regressions on the stock geometry ledger.

## Multipart or hole-bearing storage areas

Storage areas with more than one polygon part remain refused in normal
operation and comparison replay. HEC-RAS 7.0.2 geometry text stores one XY
list per storage area. The HEC examples and stock corpus supplied no multipart
or hole-bearing storage areas.

Contributions are welcome through a pull request to this library. Provide a
native Windows HEC-RAS 7.0.2 witness based on HEC example data that preserves
the pinned topology with zero mesh regeneration. The contribution must match
every emitted storage-area association dataset bitwise and introduce zero
regressions on the stock geometry ledger.

## Storage-area calibration overrides

Base and regional overrides for storage-area Infiltration and Percent
Impervious are refused before writing in normal operation and comparison
replay. Qualification requires a native Windows HEC-RAS 7.0.2 witness for both
override forms in each family.
