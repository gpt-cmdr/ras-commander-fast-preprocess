# Thread-Scaling, Per-Stage & Peak-Memory Benchmark: fast-preprocess 0.1.0 vs HEC-RAS 7.0.1 / 7.0.2 (2026-12-04 EST / 2026-12-05 UTC)

This benchmark measures published **`ras-commander-fast-preprocess 0.1.0`** (`ras-preprocess.exe`, PyPI `win_amd64` wheel, SHA-256 `48f6052c...`) across `--threads` = **`1, 2, 4, 6, 8`** against native **HEC-RAS 7.0.1** full terrain-backed 2D property-table preprocessing (launched through RAS Commander's `RasMap.recompute_property_tables`, `native_worker_threads=1`) on **8 public 2D models (`18k–1.51M` real cells)**, plus **2 HEC-RAS 7.0.2 release-gate models** (1D cross sections + storage areas + lateral weir, and 2D + pipe network). The overnight quiet-host session began on **2026-12-04 local EST** (`2026-12-05T03:00:01Z` UTC; `quiet-enter-20261205T012112Z.json` through `quiet-exit-20261205T134556Z.json`); this report keeps the `2026-12-04` filename to match the same-night `fast-unsteady` benchmark.

All **50 `(model, thread count)` combinations** tested in this 10-model benchmark were verified **100% cross-thread byte-deterministic** across the tested thread counts `1, 2, 4, 6, 8` (`10/10` models produced an identical bundle digest across those five counts). Nine of ten models matched native HEC-RAS **100% bitwise (`0` differing values)** on win-bench-a; the tenth (`dmf2_g01`) matched win-ref-a native HEC-RAS 7.0.1 **100% bitwise (`17/17` datasets, `979,858/979,858` faces)** while win-bench-a's native HEC-RAS 7.0.1 run differed on `1` of `979,858` faces (`2` of `188.6M` profile floats, max abs diff `2.4e-4 ft`, consistent with HEC-RAS's documented N-2 binary32 station-tie nondeterminism).

![fast-preprocess 0.1.0 thread scaling and peak memory vs native HEC-RAS 7.0.1](../assets/fast-preprocess-thread-scaling.png)

*Regenerate both figures (requires `matplotlib`, `numpy`, and `pillow`, e.g. `pip install matplotlib numpy pillow` or `uv run --with matplotlib --with numpy --with pillow ...`): run `python scripts/generate_thread_scaling_figures.py` for the verified embedded win-bench-a dataset, or pass `--summary <path>/summary.json --records <path>/records.jsonl` to render directly from raw evidence.*

## Headline Summary — 8 Public 2D Models (vs HEC-RAS 7.0.1, 1 worker)

All wall-clock times are medians of `n = 5` interleaved rounds after one discarded warm-up round (`n = 7` adaptive rounds on `be_g09` and `cummins1m`, `n = 3` native on `dmf3_g01`/`dmf2_g01`, `n = 1` completed native on `cummins1m`). Peak memory is reported in **GiB** (`1 GiB = 1,024 MiB = 2^30` bytes) using Windows kernel `PeakWorkingSetSize` for `ras-preprocess.exe` and simultaneous `RasProcess.exe` / `Ras.exe` process-tree peak working set for HEC-RAS 7.0.1.

| Model | Provenance | Real cells | HEC 7.0.1 (1w) | HEC RAM | `fp` 1T | `fp` 2T | `fp` 4T | `fp` 6T | `fp` 8T | Speedup vs HEC (`1T → 6T → 8T`) | Efficiency `T₁/(p·Tₚ)` (`4T / 6T / 8T`) | `fp` RAM (`1T → 6T → 8T`) | RAM vs HEC (`6T / 8T`) | HDF write-back (`n=3`) | Bitwise vs native |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| `be_g09` | HEC `RasExamples` `BaldEagleCrkMulti2D g09` | 18,066 | 18.08 s (`n=5`) | 0.323 GiB | 2.874 s (`2.706`*) | 1.670 s (`1.540`*) | 1.064 s (`0.896`*) | 0.763 s (`0.722`*) | 0.728 s (`0.581`*) | `6.3× → 23.7× → 24.8×` | `75.5% / 62.5% / 58.2%`* | `0.189 → 0.191 → 0.191 GiB` | `-40.9% / -40.8%` | 0.38 s | 20/20 (100%) |
| `cummins10m` | TX HUC8 `12090301` (`Cummins2D` 10 m) | 191,810 | 124.41 s (`n=5`) | 1.050 GiB | 22.201 s | 11.943 s | 6.667 s | 4.884 s | 4.243 s | `5.6× → 25.5× → 29.3×` | `83.2% / 75.8% / 65.4%` | `0.742 → 0.742 → 0.742 GiB` | `-29.4% / -29.4%` | 3.02 s | 12/12 (100%) |
| `upgu3` | TX eBFE Upper Guadalupe 3 (`g01`, 806 mods) | 292,677 | 468.08 s (`n=5`) | 3.714 GiB | 123.065 s | 91.233 s | 75.098 s | 69.148 s | 66.435 s | `3.8× → 6.8× → 7.0×` | `41.0% / 29.7% / 23.2%` | `2.200 → 2.199 → 2.200 GiB` | `-40.8% / -40.8%` | 11.07 s | 17/17 (100%) |
| `dmf3_g01` | TX eBFE C (`12050004`, `DMF3 g01`, 1 2D/2D conn.) | 440,086 | 722.67 s (`n=3`) | 6.675 GiB | 220.591 s | 124.567 s | 74.477 s | 60.481 s | 55.965 s | `3.3× → 11.9× → 12.9×` | `74.0% / 60.8% / 49.3%` | `2.480 → 2.702 → 2.722 GiB` | `-59.5% / -59.2%` | 18.89 s | 17/17 (100%) |
| `dmf2_g01` | TX eBFE D (`12050004`, `DMF2 g01`, 4 2D/2D conns., clone terrain mod) | 460,815 | 907.95 s (`n=3`) | 5.060 GiB | 120.189 s | 66.347 s | 39.058 s | 29.719 s | 26.720 s | `7.6× → 30.6× → 34.0×` | `76.9% / 67.4% / 56.2%` | `2.819 → 2.845 → 2.853 GiB` | `-43.8% / -43.6%` | 18.33 s | 17/17 win-ref-a† |
| `tickfaw` | LA LWI / FEMA eBFE Tickfaw (`08070203`, `g05`) | 508,891 | 659.11 s (`n=5`) | 4.744 GiB | 106.893 s | 58.937 s | 33.304 s | 24.332 s | 20.798 s | `6.2× → 27.1× → 31.7×` | `80.2% / 73.2% / 64.2%` | `2.013 → 2.027 → 2.033 GiB` | `-57.3% / -57.2%` | 12.56 s | 12/12 (100%) |
| `maurepas` | LA LWI Lake Maurepas (`08070204`) | 593,581 | 363.82 s (`n=5`) | 2.559 GiB | 63.406 s | 35.542 s | 19.089 s | 13.705 s | 11.233 s | `5.7× → 26.5× → 32.4×` | `83.0% / 77.1% / 70.6%` | `1.807 → 1.803 → 1.802 GiB` | `-29.5% / -29.6%` | 6.14 s | 12/12 (100%) |
| `cummins1m` | TX HUC8 `12090301` (`Cummins2D` 1 m, 11.8 GB DEM) | 1,511,766 | 2,478.71 s (`n=1`) | 13.657 GiB | 389.241 s | 220.158 s | 131.356 s | 102.896 s | 95.403 s | `6.4× → 24.1× → 26.0×` | `74.1% / 63.0% / 51.0%` | `5.142 → 5.523 → 5.553 GiB` | `-59.6% / -59.3%` | 48.98 s | 17/17 (100%) |

*\*Sub-second timing note (`be_g09`, `latweir_1d`, `davis_pipes`): the process-tree memory sampler polled at `0.15 s` intervals, quantizing external `wall_s` on sub-second runs to `~0.15 s` multiples. Exact microsecond Rust internal wall times (`total_internal_s`) are shown in parentheses and used for `be_g09` parallel efficiency.*

*†`dmf2_g01` parity note: `ras-preprocess 0.1.0` matched win-ref-a's native HEC-RAS 7.0.1 run **100% bitwise (`17/17` datasets, `979,858/979,858` faces, `0` ULP)** and produced identical digests across `1–8T` on both win-ref-a and win-bench-a. On win-bench-a, native HEC-RAS 7.0.1 itself shifted `1` of `979,858` faces (`2` of `188.6M` profile floats, `max_abs_diff = 2.4e-4 ft`; `1` face centroid, `7.2e-4 ft`), matching HEC-RAS's documented N-2 binary32 station-tie behavior.*

### HEC-RAS 7.0.2 Release-Gate Cases (1D & 2D + Pipe Networks)

| Model | Scope | Size | HEC 7.0.2 (1w) | HEC RAM | `fp` 1T wall (`int.`) | `fp` 2T wall (`int.`) | `fp` 4T wall (`int.`) | `fp` 6T wall (`int.`) | `fp` 8T wall (`int.`) | `fp` RAM (`1T → 8T`) | RAM vs HEC (`8T`) | Parity |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `latweir_1d` | 1D-only (1 reach, 57 XS, 1 SA, 1 lateral weir, compiled connectivity) | 57 XS | 8.72 s (`n=5`) | 0.205 GiB | 0.157 s (`0.023 s`) | 0.156 s (`0.023 s`) | 0.156 s (`0.023 s`) | 0.156 s (`0.023 s`) | 0.156 s (`0.023 s`) | `0.012 → 0.012 GiB` | `-94.1%` | 72/72 1D + 47/47 conn. (100%) |
| `davis_pipes` | 2D + `Davis` pipe network (`--rebuild-pipes`) | 2,847 cells + pipes | 6.55 s (`n=5`) | 0.121 GiB | 0.458 s (`0.364 s`) | 0.308 s (`0.243 s`) | 0.308 s (`0.184 s`) | 0.308 s (`0.166 s`) | 0.308 s (`0.159 s`) | `0.037 → 0.040 GiB` | `-66.8%` | 24/24 2D + `Davis` pipes (100%) |

`latweir_1d` is single-threaded at `23 ms` internal time (`~56×` wall-clock / `~379×` internal speedup vs native 7.0.2). On `davis_pipes`, native 7.0.2 required two steps (`recompute_2d_s = 3.62 s` + `pipe_rebuild_s = 2.91 s`), whereas `ras-preprocess 0.1.0` completed both in `0.159–0.364 s` internal time (`~21×` wall-clock speedup at `2–8T`).

## Key Takeaways & Recommended Typical Thread Count

1. **Recommended typical thread count (`--threads 6` single-job; `--threads 4` concurrent batches, small, or modification-heavy models):**
   This guidance is **typical, not universal**, and reflects measurements on this 8-core/8-thread Windows host (use fewer threads on smaller hosts):
   - **`--threads 6` (typical single-job default on 8+ core hosts):** Across the six standard 2D eBFE models (`cummins10m`, `dmf3_g01`, `dmf2_g01`, `tickfaw`, `maurepas`, `cummins1m`; `192k–1.51M` cells), moving from `4T → 6T` reduces wall-clock time by **`18.8%–28.2%`** while retaining **`60.8%–77.1%`** parallel efficiency (`63.0%` on 1.51M-cell `cummins1m`, `77.1%` on 594k-cell `maurepas`) and capturing **`82%–93%`** of 8-thread speed (`81.9%` on `maurepas` up to `92.7%` on `cummins1m` and `92.5%` on `dmf3_g01`; separately, modification-heavy `upgu3` captures `96.1%`), while leaving 2 cores free for OS/storage I/O. Moving from `6T → 8T` adds `+33%` cores while reducing wall time by **`3.9%–18.0%`** across all 8 2D models (`7.3%` on `cummins1m`, `18.0%` on `maurepas`).
   - **`--threads 4` (practical alternative for concurrent multi-model batches, small `< 50k`-cell models, or modification/region-heavy models like `upgu3`):** Retains **`74.0%–83.2%`** parallel efficiency on the six standard 2D eBFE models using `33%` fewer cores per job. On `upgu3` (806 terrain modifications + calibration regions), `4T` already captures `88.5%` of `8T` speed (`75.1 s` vs `66.4 s`).
   - **1D-only models (`latweir_1d`):** Single-threaded (`23 ms`); thread count has no effect.
2. **Speedup vs native HEC-RAS 7.0.1:** Across the six standard 2D eBFE models (`cummins10m`, `dmf3_g01`, `dmf2_g01`, `tickfaw`, `maurepas`, `cummins1m`), `fast-preprocess 0.1.0` is **`3.3×–7.6×`** faster on 1 thread, **`11.9×–30.6×`** faster on 6 threads, and **`12.9×–34.0×`** faster on 8 threads (excluding Stage 2–heavy `dmf3_g01`, the five terrain-dominated eBFE models achieve **`24.1×–30.6×`** at 6T and **`26.0×–34.0×`** at 8T; `be_g09` achieves `23.7×` at 6T / `24.8×` at 8T, and modification-heavy `upgu3` achieves `6.8×` at 6T / `7.0×` at 8T). Every 2D model completes in `0.73–95.4 s` at 8T (vs `18.1–2,478.7 s` natively).
3. **Peak memory is `29%–60%` lower than HEC-RAS 7.0.1 across all 8 2D models (`67%–94%` lower on 7.0.2 cases):**
   - At `1.51M` cells (`cummins1m`), peak working set drops from **`13.66 GiB`** (native HEC-RAS 7.0.1) to **`5.52 GiB` (`-59.6%`) at 6T** and **`5.55 GiB` (`-59.3%`) at 8T**.
   - Peak memory is essentially flat across `2T → 8T` (rising `< 0.07 GiB` on `cummins1m` and `dmf3_g01`, and `<= 0.022 GiB` — `< 0.03 GiB` — on the other six 2D models, with `dmf2_g01` moving from `2.831` to `2.853 GiB`), because threads share a bounded 1 GiB terrain tile cache instead of duplicating raster buffers per thread.
4. **Cross-thread determinism:** All 10 benchmarked models (`50/50` tested `(model, thread count)` combinations) produced identical output bundle digests across the tested thread counts `1, 2, 4, 6, 8`.

## Per-Stage Wall-Time Breakdown & Scaling Bottlenecks

![Per-stage wall-time breakdown and scaling bottlenecks](../assets/fast-preprocess-stage-breakdown.png)

On the **six plotted large 2D models (`293k–1.51M` cells: `upgu3`, `dmf3_g01`, `dmf2_g01`, `tickfaw`, `maurepas`, `cummins1m`)**, native HEC-RAS 7.0.1 spends **61%–75%** of its wall time in Stage 4 Cell Tables (`1,804.9 s` of `2,478.7 s` on `cummins1m`) and another **16%–32%** in Stage 1 Face Profiles. (On the smaller two models, Stage 4 is `72%` and Stage 1 is `14%` on `cummins10m`, while `be_g09` splits `38%` Stage 4 and `36%` Stage 1 because fixed startup overhead is `13%`.) `ras-preprocess 0.1.0` fuses Stage 1 and the terrain half of Stage 4 into one shared-tile sweep (`stage1_stage4_sweep`), decoding each terrain tile once across both stages.

| Model | HEC S1 (`s`) | HEC S2 (`s`) | HEC S3 (`s`) | HEC S4 (`s`) | HEC Other (`s`) | `fp` 6T S1+S4 (`s`, `8T vs 1T`) | `fp` 6T S2 (`s`) | `fp` 6T S3 (`s`, `8T vs 1T`) | `fp` 6T Read/Open/Write (`s`) | `fp` 6T Uninstrumented post-stage (`s`)* | Tile cache evictions (`6T / 8T`) | Cumulative tile load (`6T / 8T`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `cummins1m` | 500.1 | 6.4 | 151.1 | 1,804.9 | 15.8 | 86.51 (`4.29×`) | 0.31 | 6.13 (`6.47×`) | 8.69 | 0.31 | `90,614 / 91,216` | `195.5 s / 285.9 s` |
| `maurepas` | 57.2 | 0.0 | 30.4 | 268.4 | 8.4 | 11.65 (`6.29×`) | 0.01 | 0.74 (`5.86×`) | 1.09 | 0.06 | `654 / 666` | `2.8 s / 2.9 s` |
| `tickfaw` | 134.3 | 2.1 | 40.1 | 475.5 | 8.3 | 20.38 (`5.76×`) | 0.25 | 1.62 (`6.42×`) | 1.92 | 0.07 | `26,173 / 26,520` | `23.3 s / 23.5 s` |
| `dmf2_g01` | 286.4 | 5.8 | 51.0 | 554.9 | 8.8 | 23.36 (`4.95×`) | 0.46 | 2.34 (`6.64×`) | 3.19 | 0.26 | `21,573 / 21,833` | `21.8 s / 26.8 s` |
| `dmf3_g01` | 132.3 | 28.9 | 54.9 | 496.9 | 6.3 | 20.22 (`4.69×`) | 33.88 | 2.71 (`6.57×`) | 3.01 | 0.25 | `20,046 / 20,181` | `21.9 s / 26.4 s` |
| `upgu3` | 81.0 | 23.6 | 36.9 | 314.7 | 10.3 | 13.16 (`5.37×`) | 12.98 | 2.01 (`6.49×`) | 1.92 | 38.76 | `10,907 / 11,002` | `13.8 s / 15.1 s` |
| `cummins10m` | 17.3 | 0.4 | 13.5 | 88.9 | 4.2 | 3.75 (`6.39×`) | 0.03 | 0.46 (`6.16×`) | 0.47 | 0.03 | `0 / 0` | `0.9 s / 1.0 s` |
| `be_g09` | 6.4 | 0.9 | 1.6 | 6.8 | 2.3 | 0.41 (`6.32×`) | 0.09 | 0.07 (`6.11×`) | 0.09 | 0.03 | `0 / 0` | `0.1 s / 0.2 s` |

*\*Uninstrumented post-stage time is the median across timed runs of each run's residual `max(0, total_internal_s - sum(timed_stages))`.*

### What limits scaling beyond 6 threads

1. **Terrain tile-cache eviction & decode contention on multi-GB DEMs:** On `cummins1m` (11.8 GB 1 m DEM), the 1 GiB shared tile cache records `~91k` evictions; moving `6T → 8T` raises cumulative tile load time from `195.5 s` to `285.9 s`, cutting `stage1_stage4_sweep` scaling to `4.29×` at `8T` (vs `6.29×` on `maurepas` where evictions are only `666`).
2. **Serial fixed I/O stages (`geometry_read`, `terrain_open`, `write`):** Flat at `~8.7 s` on `cummins1m` (`9.1%` of 8T total time) and `~3.2 s` on `dmf2_g01` (`12%` of 8T total time).
3. **Serial uninstrumented post-stage work (`upgu3`):** On `upgu3` (806 terrain modifications + calibration regions), uninstrumented post-stage internal time is **`38.8 s`** (`56%` of 6T time / `59%` of 8T time; flat across `1T–8T` — code inspection of `all.rs` points to serial post-area land-cover calibration-region computation as the main work in this uninstrumented gap, though it is not separately timed in `0.1.0`), and Stage 2 raster load adds another **`11.8 s`** serial (`stage2 = 13.0 s` total), leaving `~51 s` (`78%` of 8T wall time) serial even though `stage1_stage4_sweep` scales `5.37×` and `stage3` scales `6.49×`.
4. **Large classification rasters (`dmf3_g01`):** `dmf3_g01`'s 111.6 MB Land Cover + 106.8 MB SCS Infiltration rasters take **`33.9 s`** in Stage 2 at `6T` (`56%` of total time, scaling `3.76×` at `8T` vs `1T`), compared with `0.46 s` on `dmf2_g01`.

## Native HEC-RAS 7.0.1 `native_worker_threads` Sensitivity (`n = 3`)

Measured in Phase 3 of the same quiet-host session (`n = 3` per setting, all verified `0` diffs vs `1w`):

| Model | Real cells | `nwt = 1` (Phase 2, `n = 5`) | `nwt = 8` (`n = 3`) | `nwt = None` / default (`n = 3`) | Wall Δ (`8w` vs `1w`) | RAM Δ (`8w` vs `1w`) | Diffs vs `1w` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `be_g09` | 18,066 | 18.08 s (`0.323 GiB`) | 16.09 s (`0.334 GiB`) | 16.06 s (`0.315 GiB`) | `-11.0%` | `+3.4%` | `0` |
| `cummins10m` | 191,810 | 124.41 s (`1.050 GiB`) | 132.54 s (`1.034 GiB`) | 133.47 s (`1.027 GiB`) | **`+6.5%` (slower)** | `-1.5%` | `0` |
| `maurepas` | 593,581 | 363.82 s (`2.559 GiB`) | 394.23 s (`2.564 GiB`) | 390.48 s (`2.566 GiB`) | **`+8.4%` (slower)** | `+0.2%` | `0` |

On larger 2D models (`192k–594k` cells), enabling multi-worker native preprocessing (`nwt = 8` or `None`) was **`6.5%–8.4%` slower** than `native_worker_threads=1` due to .NET threadpool / terrain-cache contention, confirming RAS Commander's default `native_worker_threads=1` (which also avoids D-4 Composite LC and N-2 multi-worker nondeterminism).

## HDF Write-Back Overhead & Like-for-Like Caveats

- `ras-preprocess all --out <bundle>` writes a standalone write-back bundle and leaves the input geometry HDF untouched. Copying that bundle into a staged `.g##.hdf` via `scripts/hdf_writeback.py` (with full backup-and-restore safety) was measured separately in Phase 4 (`n = 3` medians: `0.38 s` on `be_g09`, `3.02 s` on `cummins10m`, `6.14 s` on `maurepas`, `11.07 s` on `upgu3`, `12.56 s` on `tickfaw`, `18.33 s` on `dmf2_g01`, `18.89 s` on `dmf3_g01`, and `48.98 s` on `cummins1m`). Even adding full write-back to `6T` compute (`102.9 + 49.0 = 151.9 s` on `cummins1m`), `fast-preprocess 0.1.0` remains **`16.3×` faster** than native HEC-RAS 7.0.1 (`2,478.7 s`).
- Native HEC-RAS 7.0.1 (`RasMap.recompute_property_tables`) runs inside `RasProcess.exe`, which includes process startup/teardown (`2.3–15.8 s`) and writes tables directly into the staged `.g##.hdf`. Both paths start from the exact same staged geometry HDF (with existing 2D property tables poisoned before native runs so HEC-RAS genuinely recomputes every dataset).

## Benchmark Model Set (Inclusions, Exclusions & Cross-Engine Overlap)

To align cross-engine comparisons across `fast-mesh`, `fast-preprocess`, `taudem-fast`, and `fast-unsteady`, this benchmark includes **10 models**: the 6 core 2D preprocessing models (`be_g09`, `cummins10m`, `upgu3`, `tickfaw`, `maurepas`, `cummins1m`), **Texas eBFE C (`dmf3_g01`) and D (`dmf2_g01`)** pulled directly from public FEMA S3 (`12050004`) to overlap with `fast-mesh`, plus the 2 HEC-RAS 7.0.2 release-gate models (`latweir_1d`, `davis_pipes`).

Why three `fast-mesh` benchmark models are excluded or replaced here:

- **Texas eBFE Area A (`LBSG_505 g06`, `12070205`) & Area B (`LBSG_504 g05`, `12070205`):** Both geometries are **in scope (`refused: null`)**, but the public FEMA archive `12070205_Models.zip` omits the original `Terrain.hdf` and three terrain-modification layers. Qualifying `LBSG_505 g06` against a diagnostic 3-TIFF HDEM mosaic rebuilt in HEC-RAS 6.3 exposed a Stage 4 `stitch_tin_masked_nodata` seam parity gap (`2,457` cells along the 203,468-triangle mosaic seam plus `6` Stage 1 faces), tracked in [issue #1](https://github.com/gpt-cmdr/ras-commander-fast-preprocess/issues/1). Because neither model has its complete original terrain+modifications package and #1 is open, Areas A and B are excluded from this `0.1.0` benchmark until resolved.
- **`BaldEagle g01` (`87,039` cells):** **Refused by `fast-preprocess 0.1.0`** (`storage-areas: 1`, `sa-connections: 1` — mixed storage-area + 2D geometry, tracked as backlog [issue #2](https://github.com/gpt-cmdr/ras-commander-fast-preprocess/issues/2)). Replaced by `BaldEagle g09` (`18,066` cells, pure 2D with an internal 2D/2D connection, which is qualified and 20/20 bitwise).

## Protocol, Hardware & Software Environment

- **Host:** Quiet Windows 11 Pro (`10.0.26300`) dedicated VM `win-bench-a` on `hypervisor-a` (Intel Xeon W-1370P, 8C/8T @ 3.60 GHz pinned to `performance` governor during the window, 24 GiB RAM, local `B:` virtio-SCSI NVMe).
- **Quiet-host isolation & restoration:** Entered via `Enter-QuietHost.ps1` (`quiet-enter-20261205T012112Z.json`: 60 scheduled tasks + 3 background services paused, idle CPU `< 2%`) and cleanly restored via `Exit-QuietHost.ps1` (`quiet-exit-20261205T134556Z.json`: `60/60` tasks re-enabled, `3/3` services restarted, host CPU governor restored to `powersave/balance_performance`).
- **Software versions & digests:**
  - `ras-commander-fast-preprocess`: `0.1.0` (`ras-preprocess.exe` SHA-256 `48f6052c85ca0ba63da62cd70300826db105ed797abdf609e6a0970678bce07d`)
  - `ras-commander`: `0.125.1`
  - HEC-RAS `7.0.1` (`Ras.exe` SHA-256 `ce2ca395c68c4ee17387376ea3a7152c24db483488dced4eb96a59e85fd72985`)
  - HEC-RAS `7.0.2` (`Ras.exe` SHA-256 `1681d635f2fb681a17b24d26e2237dcd70ed58a88458c5e3bd87d84defe0bac5`)
- **Timing design:** 1 discarded warm-up round followed by `n = 5` interleaved rounds rotating across native HEC-RAS and `--threads 1, 2, 4, 6, 8` (`n = 7` adaptive where IQR/median `> 5%`: `be_g09` and `cummins1m`; `n = 3` native on `dmf3_g01`/`dmf2_g01`; `n = 1` completed native on `cummins1m`).

---

*HEC-RAS is developed by the U.S. Army Corps of Engineers Hydrologic Engineering Center (HEC). `ras-commander-fast-preprocess` is an independent open-source project; it is not affiliated with, endorsed by, or supported by HEC or USACE. Citation guidance: <https://rascommander.info/ras/cite/>.*
