# Native Mapper worker sweep on HEC-RAS 7.0.1

**Finding.** RAS Mapper uses additional CPU when the launcher raises the managed worker limit, and the paired Cummins pass was about 10% faster at four workers. Ether Hollow and Cummins reproduced their archived hydraulic datasets across all limits. A long-face stress geometry produced different face curves across repeated runs at every limit, including one worker. The worker limit alone cannot guarantee bitwise repeatability.

## Test method

The [benchmark harness](../scripts/native_benchmark.py) calls the RAS Commander RasMap.recompute_property_tables API on a fresh writable copy for every run. Within the benchmark process it overrides the existing launcher helper so the child receives the chosen COMPlus worker limits. The native API, plan settings and installed binaries were unchanged. An isolated Python.NET probe confirmed that CLR 4.0.30319.42000 reports the requested minimum and maximum worker counts of 1, 2, 4 or 8. This limit covers managed pool workers. It does not limit the invoking thread or other OS threads.

Inputs were checked against the retained manifests, including compiled geometry, authored geometry and declared dependencies. Native phase timings come from the Mapper log. API wall time includes worker startup and excludes staging and comparison. Child CPU is user plus system time sampled across the worker process tree. The host exposed eight logical CPUs and had changing background load. Initial order was 1, 8, 4, 2. Cummins was repeated in reverse order for the one- and four-worker comparison. These are experimental comparisons, and the initial difference across limits includes host drift.

The post-run audit checked object paths, dataset shapes and stored HDF types, array payload bits, and attributes on every HDF object. It found identical dataset payloads across limits on both primary models, with only the per-area Property Tables Last Computed attribute differing in the observed logical HDF contents. Whole-file hashes are recorded separately.

## Timings

| Fixture and run | Workers | Native 2D pass (s) | Cell tables (s) | API wall (s) |
|---|---:|---:|---:|---:|
| Ether Hollow | 1 | 9.87 | 6.34 | 20.00 |
| Ether Hollow | 2 | 8.88 | 5.70 | 17.11 |
| Ether Hollow | 4 | 9.62 | 6.06 | 14.31 |
| Ether Hollow | 8 | 9.31 | 6.07 | 14.90 |
| Cummins | 1 | 188.25 | 159.57 | 198.67 |
| Cummins | 2 | 101.96 | 83.73 | 106.58 |
| Cummins | 4 | 108.00 | 90.42 | 113.13 |
| Cummins | 8 | 168.22 | 142.35 | 174.42 |
| Cummins repeat | 4 | 85.55 | 69.93 | 89.92 |
| Cummins repeat | 1 | 95.35 | 76.74 | 99.62 |

In the Cummins repeat, the four-worker pass used 178.36 child CPU-seconds in 89.92 wall seconds, versus 138.75 CPU-seconds in 99.62 wall seconds with one worker. The additional CPU use and shorter pass support real parallel activity. It sits inside terrain resampling and other existing parallel regions, while the loop across cell hydraulic curves remains serial. The timings do not isolate the raster decoder's contribution.

## Long-face result

A diagnostic variant used the existing Ether Hollow terrain, a rectangular domain and four authored computation points. It produced 12 faces, six with profiles longer than 1,000 points and a maximum of 6,457 points. All ten Mapper runs succeeded, but each produced a distinct tracked payload, including all three runs capped at one managed worker. Differences localized to the same six long faces in every comparison against the corresponding one-worker start. Affected datasets were Faces Area Elevation Info, Faces Area Elevation Values, and Faces Low Elevation Centroid. Curve row counts also changed. Profile samples and cell-table data remained bitwise equal. This observation is consistent with a shared face accumulator. The benchmark does not prove the precise cause.

The preliminary geometry-preprocessor call returned native exit code 0 and a compiled 2D HDF, but RAS Commander marked it incomplete because of bootstrap the native routine messages and an empty (0, 0) Faces Perimeter Values table. The compiled HDF was then supplied as the identical input to each independently successful Mapper pass. This variant is a diagnostic for repeatability of that code path. It is not a solver-ready geometry or an engineering model.

## Decision

Keep the production default. For regional throughput, qualify multiple native processes on independent project copies under a shared CPU and memory budget. For a direct vendor patch experiment, establish a supported long-face fixture and fix or isolate the accumulation path first. A useful prototype would test a serial long-profile path, or thread-local accumulators with the native serial combination order where achievable. Require repeatability across worker limits and same-limit runs before studying parallel cell dispatch. Preserve a single cell-index-ordered HDF writer and audit shared terrain/HDF state separately.

[Machine-readable benchmark and HDF comparison evidence](../evidence/native-worker-sweep-701.json).
