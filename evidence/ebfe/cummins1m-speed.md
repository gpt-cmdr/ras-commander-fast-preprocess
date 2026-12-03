### cummins1m

Native 7.0.1, one worker (3 runs, all (contended included)): wall 5775.21 s, 2D pass 5739.55 s.

**baseline-g** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 8 thr |
|---|---:|---:|---:|
| Stage 1 loop | 1001.93 | 128.70 (n=1, c=1) | 20.12 (n=1, c=1) |
| Stage 1 terrain open | — | 133.00 (n=1, c=1) | 123.79 (n=1, c=1) |
| Stage 1 geometry read | — | — | — |
| Stage 1 process wall | — | 298.90 (n=1, c=1) | 184.27 (n=1, c=1) |
| Stage 2 (native-compatible), total | 4.72 | 13.49 (n=1, c=1) | 12.51 (n=1) |
| Stage 2 (corrected), total | — | 13.29 (n=1, c=1) | 12.65 (n=1) |
| Stage 4 loop | 4467.61 | 301.31 (n=1, c=1) | 197.65 (n=1) |
| Stage 4 terrain open | — | 126.38 (n=1, c=1) | 119.00 (n=1) |
| Stage 4 geometry read | — | — | — |
| Stage 4 process wall | — | 446.50 (n=1, c=1) | 335.62 (n=1) |

**workstream-h** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| Stage 1 loop | 1001.93 | 128.29 (n=1, c=1) | 60.23 (n=3) | 36.27 (n=3) | 27.45 (n=3, c=1) |
| Stage 1 terrain open | — | 0.14 (n=1, c=1) | 0.12 (n=3) | 0.12 (n=3) | 0.13 (n=3, c=1) |
| Stage 1 geometry read | — | 1.06 (n=1, c=1) | 0.66 (n=3) | 0.57 (n=3) | 0.49 (n=3, c=1) |
| Stage 1 process wall | — | 153.88 (n=1, c=1) | 84.07 (n=3) | 60.53 (n=3) | 53.80 (n=3, c=1) |
| Stage 2 (native-compatible), total | 4.72 | 1.85 (n=1) | 1.06 (n=3) | 0.79 (n=3) | 0.75 (n=3) |
| Stage 2 (corrected), total | — | 1.71 (n=1) | 1.07 (n=3) | 0.82 (n=3) | 0.78 (n=3) |
| Stage 4 loop | 4467.61 | 249.88 (n=1, c=1) | 121.05 (n=3) | 63.90 (n=3) | 41.16 (n=3, c=1) |
| Stage 4 terrain open | — | 0.06 (n=1, c=1) | 0.04 (n=3) | 0.04 (n=3) | 0.05 (n=3, c=1) |
| Stage 4 geometry read | — | 9.20 (n=1, c=1) | 4.39 (n=3) | 2.60 (n=3) | 1.82 (n=3, c=1) |
| Stage 4 process wall | — | 264.43 (n=1, c=1) | 130.66 (n=3) | 71.68 (n=3) | 48.60 (n=3, c=1) |
| `all` end to end (process wall) | 5775.21 | 394.17 (n=1) | 207.01 (n=3) | 119.07 (n=3) | 90.39 (n=3, c=1) |
| `all`: geometry read | — | 1.06 | 0.71 | 0.52 | 0.49 |
| `all`: terrain open | — | 0.17 | 0.12 | 0.12 | 0.13 |
| `all`: stage1 | 1001.93 | 117.94 | 61.17 | 37.30 | 32.11 |
| `all`: stage2 | 4.72 | 0.52 | 0.40 | 0.37 | 0.50 |
| `all`: stage3 | 172.89 | 31.75 | 16.22 | 8.73 | 5.40 |
| `all`: stage4 | 4467.61 | 235.06 | 120.90 | 64.55 | 43.61 |
| `all`: write | — | 7.22 | 6.95 | 6.90 | 7.27 |
| Stage 3 (dump, min of 3 per run) | 172.89 | 31.03 | 15.92 | 8.50 | 4.75 |

**workstream-h-all** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| `all` end to end (process wall) | 5775.21 | 404.65 (n=1) | 213.41 (n=3) | 122.67 (n=3) | 89.09 (n=3) |
| `all`: geometry read | — | 1.04 | 0.65 | 0.54 | 0.48 |
| `all`: terrain open | — | 0.13 | 0.12 | 0.12 | 0.13 |
| `all`: stage1 | 1001.93 | 116.11 | 61.95 | 38.34 | 31.39 |
| `all`: stage2 | 4.72 | 0.59 | 0.35 | 0.26 | 0.25 |
| `all`: stage3 | 172.89 | 31.63 | 16.34 | 8.74 | 5.23 |
| `all`: stage4 | 4467.61 | 246.91 | 126.65 | 66.99 | 43.56 |
| `all`: write | — | 7.72 | 6.93 | 6.97 | 7.06 |

