### cummins10m

**baseline-g** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| Stage 1 loop | — | 2.58 (n=3, c=3) | 1.38 (n=3, c=1) | 0.85 (n=3, c=1) | 0.68 (n=3) |
| Stage 1 terrain open | — | 1.27 (n=3, c=3) | 1.26 (n=3, c=1) | 1.26 (n=3, c=1) | 1.29 (n=3) |
| Stage 1 geometry read | — | — | — | — | — |
| Stage 1 process wall | — | 5.60 (n=3, c=3) | 4.48 (n=3, c=1) | 3.84 (n=3, c=1) | 3.78 (n=3) |
| Stage 2 (native-compatible), total | — | 0.95 (n=3) | 0.92 (n=3) | 0.91 (n=3) | 0.90 (n=3) |
| Stage 2 (corrected), total | — | 0.96 (n=3) | 0.94 (n=3) | 0.92 (n=3) | 0.92 (n=3) |
| Stage 4 loop | — | 18.42 (n=3, c=3) | 9.69 (n=3, c=3) | 4.86 (n=3, c=3) | 3.27 (n=3, c=3) |
| Stage 4 terrain open | — | 1.27 (n=3, c=3) | 1.29 (n=3, c=3) | 1.27 (n=3, c=3) | 1.29 (n=3, c=3) |
| Stage 4 geometry read | — | — | — | — | — |
| Stage 4 process wall | — | 21.14 (n=3, c=3) | 12.47 (n=3, c=3) | 7.64 (n=3, c=3) | 6.04 (n=3, c=3) |

**workstream-h** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| Stage 1 loop | — | 2.66 (n=3) | 1.50 (n=3) | 0.88 (n=3) | 0.72 (n=3) |
| Stage 1 terrain open | — | 0.00 (n=3) | 0.00 (n=3) | 0.00 (n=3) | 0.00 (n=3) |
| Stage 1 geometry read | — | 0.18 (n=3) | 0.18 (n=3) | 0.18 (n=3) | 0.18 (n=3) |
| Stage 1 process wall | — | 3.69 (n=3) | 2.58 (n=3) | 1.96 (n=3) | 1.78 (n=3) |
| Stage 2 (native-compatible), total | — | 0.27 (n=3) | 0.24 (n=3) | 0.23 (n=3) | 0.23 (n=3) |
| Stage 2 (corrected), total | — | 0.27 (n=3) | 0.24 (n=3) | 0.23 (n=3) | 0.23 (n=3) |
| Stage 4 loop | — | 16.75 (n=3, c=1) | 8.51 (n=3, c=1) | 4.33 (n=3) | 2.42 (n=3) |
| Stage 4 terrain open | — | 0.00 (n=3, c=1) | 0.00 (n=3, c=1) | 0.00 (n=3) | 0.00 (n=3) |
| Stage 4 geometry read | — | 0.46 (n=3, c=1) | 0.33 (n=3, c=1) | 0.29 (n=3) | 0.28 (n=3) |
| Stage 4 process wall | — | 17.80 (n=3, c=1) | 9.41 (n=3, c=1) | 5.22 (n=3) | 3.30 (n=3) |
| `all` end to end (process wall) | — | 21.84 (n=3, c=2) | 11.54 (n=3, c=1) | 6.35 (n=3) | 4.16 (n=3) |
| `all`: geometry read | — | 0.18 | 0.18 | 0.18 | 0.18 |
| `all`: terrain open | — | 0.00 | 0.00 | 0.00 | 0.00 |
| `all`: stage1 | — | 2.71 | 1.55 | 0.92 | 0.77 |
| `all`: stage2 | — | 0.08 | 0.06 | 0.05 | 0.05 |
| `all`: stage3 | — | 2.28 | 1.26 | 0.66 | 0.54 |
| `all`: stage4 | — | 16.12 | 8.03 | 4.11 | 2.20 |
| `all`: write | — | 0.32 | 0.32 | 0.32 | 0.33 |

**workstream-h-all** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| `all` end to end (process wall) | — | 23.10 (n=3, c=2) | 12.05 (n=3) | 6.71 (n=3) | 4.20 (n=3) |
| `all`: geometry read | — | 0.18 | 0.18 | 0.18 | 0.18 |
| `all`: terrain open | — | 0.00 | 0.00 | 0.00 | 0.00 |
| `all`: stage1 | — | 2.77 | 1.54 | 1.04 | 0.72 |
| `all`: stage2 | — | 0.08 | 0.05 | 0.04 | 0.04 |
| `all`: stage3 | — | 2.28 | 1.23 | 0.66 | 0.42 |
| `all`: stage4 | — | 17.44 | 8.61 | 4.37 | 2.37 |
| `all`: write | — | 0.32 | 0.32 | 0.32 | 0.33 |

