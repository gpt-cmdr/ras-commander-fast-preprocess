# Native 7.0.1 stage profiling

**Finding.** Stage 4 (cell tables) is the largest native stage on three of the four fixtures: 46% of the 2D pass on `weise-701`, 63% on `ether-hollow-701` and 79% on `cummins-ebfe-701` (69.05 s of 87.43 s). On `bald-eagle-701`, which samples two terrain sources, Stage 1 (face profiles) is the largest stage at 45%, against 39% for Stage 4. The hypothesis that the first stage takes the most time holds only for `bald-eagle-701`. Raising the managed worker limit from one to four roughly halved Stage 1 on `bald-eagle-701` (5.65 s to 2.85 s) but reduced Stage 4 by only 6–7% on both fixtures tested (`cummins-ebfe-701` 69.05 s to 64.65 s; `bald-eagle-701` 4.82 s to 4.48 s), which is consistent with a serial cell loop. Staging `bald-eagle-701` on SMB instead of local NVMe added 0.30 s (2%) of wall time, inside the run-to-run spread.

Machine-readable results: [evidence/stage-profile-701.json](../evidence/stage-profile-701.json).

## Method

[scripts/profile_stages.py](../scripts/profile_stages.py) calls the public RAS Commander API `RasMap.recompute_property_tables()` with `hecras_version="7.0.1"` on a fresh disposable copy of each fixture for every run. HEC-RAS was not modified or invoked by any other route.

- **Staging.** Each run copies the geometry HDF, authored geometry, project, `.rasmap`, the oracle manifest's declared dependencies and the terrain/classification companion files (`.vrt`, `.tif`, `.hdf`, `.prj`) into a new folder. Primary runs use a temporary folder on local NVMe (`C:\`). One comparison run stages `bald-eagle-701` under `working\` on the SMB-backed `H:\` drive. The staged geometry HDF must match the oracle's full-file SHA-256 before the run starts. All staged copies are deleted after the run.
- **Stage timing.** Stage times are parsed from the native Mapper log lines `LAYER=2D Face Profiles Time (1/4)`, `LAYER=2D Manning's n layer time (2/4)`, `LAYER=2D Face Tables time (3/4)`, `LAYER=2D Cell Tables time (4/4)` and `2D Flow Area '<name>' tables complete`. HEC-RAS reports them at 0.01 s resolution. "Other" is the 2D total minus the four stages (finalization inside the area pass). The timers include any I/O performed within each phase.
- **Wall and startup.** Wall time is measured around the API call only; staging, workload inspection and oracle capture are outside the timer. Startup/teardown is wall time minus the native 2D total: worker launch, HDF runtime verification, file open/close and any work outside the 2D area pass.
- **Worker limit.** The script patches `_native_worker_environment.worker_environment` so the child receives the chosen managed worker limit (1 for primary runs, 4 for the scaling check). As noted in the [native worker sweep](native-worker-sweep.md), this limits CLR pool workers, not the invoking thread or other OS threads.
- **Repeats.** Three one-worker runs per fixture on local NVMe. One four-worker run for `bald-eagle-701` and `cummins-ebfe-701`. One SMB run for `bald-eagle-701`. Summaries report medians; each stage median is taken independently, so stage medians need not sum to the median total. Single runs carry no spread estimate.
- **Process metrics.** A 50 ms sampler reads the child process tree with `psutil`: cumulative user + system CPU, peak RSS of any child, active and total thread counts, and process I/O counters. CPU utilization is CPU time divided by wall time (1.0 = one fully busy logical CPU). Windows I/O counters count all read/write calls, including those served from the file cache, so they measure requested bytes rather than physical disk traffic.
- **Dataset check.** After each run, the script hashes every tracked dataset (payload bits, shape, HDF type and attributes) with [scripts/oracle.py](../scripts/oracle.py) and lists the datasets that differ from the staged input, which is the archived oracle HDF.

**Host.** Windows workstation with 8 logical CPUs, HEC-RAS 7.0.1 (`bin64\hdf5.dll` identity verified on every run). Background load was not controlled.

## Fixtures

| Fixture | Units | Active cells | Faces | Profile points (mean / max) | Rasters staged |
|---|---|---:|---:|---|---|
| `weise-701` | SI | 2,702 | 5,599 | 2.10 / 17 | 0.01 m DEM (0.03 MB), land cover |
| `ether-hollow-701` | US Customary | 10,201 | 20,797 | 18.43 / 196 | One terrain TIFF (8.9 MB) |
| `bald-eagle-701` | US Customary | 18,066 | 37,594 | 17.74 / 103 | Two terrain TIFFs (178.2 MB + 11.3 MB), land cover, soils |
| `cummins-ebfe-701` | SI | 191,810 | 429,628 | 15.08 / 83 | 10 m DEM (272.0 MB), NLCD 2021 |

## Stage shares

Median share of the native 2D pass, one worker, local NVMe. Each character is 2%; digits are stage numbers and `.` is other time inside the 2D pass.

```text
weise-701         |111111111112222223344444444444444444444444........|
ether-hollow-701  |1111111333333333334444444444444444444444444444444.|
bald-eagle-701    |11111111111111111111111222233334444444444444444444|
cummins-ebfe-701  |11111133334444444444444444444444444444444444444444|
```

| Fixture | Stage 1 face profiles | Stage 2 Manning's n / classifications | Stage 3 face tables | Stage 4 cell tables | Other |
|---|---:|---:|---:|---:|---:|
| `weise-701` | 22.95% | 11.48% | 3.28% | **45.90%** | 14.75% |
| `ether-hollow-701` | 13.17% | 0.22% | 21.21% | **62.95%** | 2.23% |
| `bald-eagle-701` | **45.16%** | 7.51% | 8.07% | 38.53% | 0.72% |
| `cummins-ebfe-701` | 12.88% | 0.48% | 7.37% | **78.98%** | 0.16% |

## Per-fixture results

One worker, local NVMe, three runs. Times are medians in seconds; ranges are min–max across the three runs.

### Timing

| Fixture | Wall | Wall range | Startup/teardown | 2D total | 2D range | Stage 1 | Stage 2 | Stage 3 | Stage 4 | Other |
|---|---:|---|---:|---:|---|---:|---:|---:|---:|---:|
| `weise-701` | 2.27 | 2.24–4.01 | 1.66 | 0.61 | 0.60–0.65 | 0.14 | 0.07 | 0.02 | 0.28 | 0.09 |
| `ether-hollow-701` | 6.20 | 6.08–6.25 | 1.67 | 4.48 | 4.46–4.58 | 0.59 | 0.01 | 0.95 | 2.82 | 0.10 |
| `bald-eagle-701` | 14.49 | 14.02–19.47 | 1.98 | 12.51 | 12.19–16.59 | 5.65 | 0.94 | 1.01 | 4.82 | 0.09 |
| `cummins-ebfe-701` | 91.39 | 89.66–93.22 | 3.94 | 87.43 | 85.91–89.28 | 11.26 | 0.42 | 6.44 | 69.05 | 0.14 |

Startup/teardown is 73% of wall time on `weise-701`, 27% on `ether-hollow-701`, 14% on `bald-eagle-701` and 4% on `cummins-ebfe-701`. The first run of `weise-701` (4.01 s wall, 3.36 s startup) and of `bald-eagle-701` (16.59 s 2D pass) were slower than the following two; the medians exclude those outliers.

### Throughput

| Fixture | Stage 1 faces/s | Stage 1 profile points/s | Stage 3 faces/s | Stage 4 active cells/s | 2D active cells/s |
|---|---:|---:|---:|---:|---:|
| `weise-701` | 39,993 | 84,057 | 279,950 | 9,650 | 4,430 |
| `ether-hollow-701` | 35,249 | 649,771 | 21,892 | 3,617 | 2,277 |
| `bald-eagle-701` | 6,654 | 118,032 | 37,222 | 3,748 | 1,444 |
| `cummins-ebfe-701` | 38,155 | 575,258 | 66,712 | 2,778 | 2,194 |

Stage 1 on `bald-eagle-701` processes faces about 5–6 times more slowly than on the other three fixtures, although its mean profile length (17.74 points) is similar to `ether-hollow-701` and `cummins-ebfe-701`. It is the only fixture with two terrain sources; the 178 MB `Terrain50.baldeagledem.tif` is the largest per-area raster in the set. Stage 4 throughput falls from 3,617–3,748 cells/s on the medium fixtures to 2,778 cells/s on `cummins-ebfe-701`.

### Process metrics

| Fixture | CPU time (s) | CPU utilization | Peak RSS (MB) | Read (MB) | Write (MB) |
|---|---:|---:|---:|---:|---:|
| `weise-701` | 2.42 | 1.05 | 121 | 3.37 | 0.12 |
| `ether-hollow-701` | 7.94 | 1.29 | 169 | 12.80 | 14.63 |
| `bald-eagle-701` | 21.44 | 1.50 | 393 | 43.96 | 13.40 |
| `cummins-ebfe-701` | 130.88 | 1.45 | 1,050 | 678.74 | 108.35 |

CPU utilization is the median of the per-run values. With one managed worker the native process used 1.05–1.50 logical CPUs, so some work runs outside the limited pool. On `cummins-ebfe-701` the process requested 678.74 MB of reads, about 2.5 times the 272 MB DEM; on `bald-eagle-701` it requested 43.96 MB against 189.5 MB of terrain. The counters include cached reads and do not attribute bytes to a stage.

## Four-worker comparison

Local NVMe; one four-worker run compared with the one-worker median.

| Fixture | Metric | 1 worker (median) | 4 workers | Change |
|---|---|---:|---:|---:|
| `bald-eagle-701` | Wall (s) | 14.49 | 11.12 | −23% |
| | 2D total (s) | 12.51 | 9.29 | −26% |
| | Stage 1 (s) | 5.65 | 2.85 | −50% |
| | Stage 2 (s) | 0.94 | 0.96 | +2% |
| | Stage 3 (s) | 1.01 | 0.90 | −11% |
| | Stage 4 (s) | 4.82 | 4.48 | −7% |
| | CPU time (s) / utilization | 21.44 / 1.50 | 25.81 / 2.32 | |
| `cummins-ebfe-701` | Wall (s) | 91.39 | 82.90 | −9% |
| | 2D total (s) | 87.43 | 79.10 | −10% |
| | Stage 1 (s) | 11.26 | 7.69 | −32% |
| | Stage 2 (s) | 0.42 | 0.41 | −2% |
| | Stage 3 (s) | 6.44 | 6.21 | −4% |
| | Stage 4 (s) | 69.05 | 64.65 | −6% |
| | CPU time (s) / utilization | 130.88 / 1.45 | 165.11 / 1.99 | |

Stage 1 scales with the worker limit; Stages 2–4 change little. At four workers Stage 4 rises to 48% of the `bald-eagle-701` 2D pass and 82% on `cummins-ebfe-701`. Both four-worker runs reproduced every tracked dataset. The [native worker sweep](native-worker-sweep.md) reports a similar ~10% Cummins gain at four workers.

## SMB comparison

`bald-eagle-701`, one worker; one SMB run (`H:\`) compared with the local NVMe median.

| Metric | Local NVMe (median) | SMB `H:\` | Difference |
|---|---:|---:|---:|
| Wall (s) | 14.49 | 14.79 | +0.30 s (+2.0%) |
| Startup/teardown (s) | 1.98 | 2.39 | +0.41 s |
| 2D total (s) | 12.51 | 12.40 | −0.11 s |
| Stage 1 / 2 / 3 / 4 (s) | 5.65 / 0.94 / 1.01 / 4.82 | 5.62 / 0.95 / 0.93 / 4.79 | within 0.08 s |
| Read / write (MB) | 43.96 / 13.40 | 43.98 / 13.41 | — |

The SMB run falls inside the local wall range (14.02–19.47 s). For this 15 MB geometry HDF and roughly 190 MB of terrain, the SMB penalty was confined to startup/teardown and was small. This single run does not characterize larger models, cold caches or concurrent campaign load.

## Dataset parity and the `weise-701` mismatch

`ether-hollow-701`, `bald-eagle-701` and `cummins-ebfe-701` reproduced every tracked dataset of their archived oracles in all runs, including the four-worker and SMB runs. Every run of every fixture produced a different whole-file SHA-256, because HEC-RAS rewrites timestamps such as `Property Tables Last Computed`. The three distinct `weise-701` file hashes are therefore not evidence of non-repeatability by themselves.

All three `weise-701` runs (`all_runs_matched_oracle: false`) differed from the archived `Weise.g08.hdf` in the same three datasets of `2DArea`:

- `Faces Profile Values` (Stage 1 output)
- `Faces Area Elevation Values` (Stage 3 output)
- `Faces Low Elevation Centroid` (Stage 3 output)

Every other tracked record matched the archive, including `Faces Profile Info`, `FacePoints Elevation`, `Faces Area Elevation Info`, `Faces Minimum Elevation`, all five cell datasets and the `Sediment Bed Material` classification. Profile and table row counts are therefore unchanged; the profile station/elevation payload changed and propagated into the face area tables and low-elevation centroids. The unit attributes are not the cause: `Cells Volume Elevation Values` carries the same `ft` unit labels and matched, and `Faces Low Elevation Centroid` has no unit attribute but still differs.

This does not match the long-face the native parallel loop signature described in the implementation plan (section 6) and the [native worker sweep](native-worker-sweep.md). That case involved faces longer than 1,000 profile points, left profile samples bitwise equal and changed `Faces Area Elevation Info` row counts. `weise-701` has a maximum of 17 profile points per face, the difference starts in the Stage 1 profile values, and the Info tables are unchanged.

The evidence points to an archive-baseline mismatch: a fresh 7.0.1 Mapper pass does not reproduce the face profiles stored in the archived HDF, while the same three datasets fail identically in every run. The [Weise 6.6 replay](research.md) behaved the same way: three fresh runs agreed with one another but differed from the archive in face area table rows and five low-elevation centroids. The archive also carries the SI/ft attribute discrepancy recorded in [oracles/README.md](../oracles/README.md) (root `Units System` = `SI Units`, `/Geometry` `SI Units` = `False`, table units `ft`). The cause is not assigned.

Run-to-run equality among the three fresh `weise-701` outputs is not established. `profile_stages.py` compares each run only with the staged input and deletes the output, so the evidence shows that each run differs from the archive in the same datasets, not that the three runs are bitwise identical to one another. Plan item P0.2 remains open: retain three fresh `weise-701` outputs, compare their dataset hashes with one another, capture `oracles/weise-701-mapper.json` if they agree, and localize the first differing face profile against the archive.

## Implications

- Stage 4 is the main performance target for the larger and denser fixtures, and it barely responds to the native worker limit. A parallel, tile-cached cell kernel addresses most of the measured 2D time on `cummins-ebfe-701`.
- Stage 1 is not negligible: it is the largest stage on multi-source terrain (`bald-eagle-701`) and 13% of `cummins-ebfe-701`. Native Stage 1 already scales with workers, so the Rust gain there depends on per-face sampling cost rather than parallelism alone.
- Startup/teardown (1.66–3.94 s) is most of the wall time on small models such as `weise-701`. For those models, amortizing worker startup across geometries is a separate lever from the stage kernels.
- Use the fresh-run baseline, not the archive, as the `weise-701` parity target once its repeatability is confirmed.
