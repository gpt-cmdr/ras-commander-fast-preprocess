### tickfaw

Native 7.0.1, one worker (3 runs, uncontended): wall 525.89 s, 2D pass 517.17 s.

**baseline-g** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| Stage 1 loop | 105.35 | 28.60 (n=3, c=3) | 15.12 (n=1, c=1) | 10.41 (n=1, c=1) | 5.47 (n=3, c=2) |
| Stage 1 terrain open | — | 40.65 (n=3, c=3) | 40.97 (n=1, c=1) | 40.98 (n=1, c=1) | 40.88 (n=3, c=2) |
| Stage 1 geometry read | — | — | — | — | — |
| Stage 1 process wall | — | 78.55 (n=3, c=3) | 65.66 (n=1, c=1) | 61.06 (n=1, c=1) | 56.08 (n=3, c=2) |
| Stage 2 (native-compatible), total | 1.71 | 4.10 (n=3, c=3) | 3.78 (n=1) | 3.72 (n=1) | 3.81 (n=3, c=1) |
| Stage 2 (corrected), total | — | 4.09 (n=3, c=3) | 3.80 (n=1, c=1) | 3.81 (n=1, c=1) | 3.81 (n=3, c=2) |
| Stage 4 loop | 388.93 | 104.21 (n=3, c=3) | 54.79 (n=1, c=1) | 33.11 (n=1, c=1) | 33.47 (n=3, c=3) |
| Stage 4 terrain open | — | 41.23 (n=3, c=3) | 40.93 (n=1, c=1) | 41.43 (n=1, c=1) | 41.57 (n=3, c=3) |
| Stage 4 geometry read | — | — | — | — | — |
| Stage 4 process wall | — | 151.40 (n=3, c=3) | 100.98 (n=1, c=1) | 79.89 (n=1, c=1) | 80.54 (n=3, c=3) |

**workstream-h** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| Stage 1 loop | 105.35 | 33.19 (n=3, c=1) | 18.59 (n=3, c=3) | 10.43 (n=3, c=3) | 7.23 (n=3, c=2) |
| Stage 1 terrain open | — | 0.07 (n=3, c=1) | 0.07 (n=3, c=3) | 0.07 (n=3, c=3) | 0.07 (n=3, c=2) |
| Stage 1 geometry read | — | 0.44 (n=3, c=1) | 0.42 (n=3, c=3) | 0.38 (n=3, c=3) | 0.38 (n=3, c=2) |
| Stage 1 process wall | — | 39.72 (n=3, c=1) | 25.69 (n=3, c=3) | 17.35 (n=3, c=3) | 14.41 (n=3, c=2) |
| Stage 2 (native-compatible), total | 1.71 | 1.06 (n=3) | 0.83 (n=3) | 0.71 (n=3) | 0.66 (n=3) |
| Stage 2 (corrected), total | — | 1.17 (n=3) | 0.83 (n=3) | 0.72 (n=3) | 0.70 (n=3) |
| Stage 4 loop | 388.93 | 76.76 (n=3, c=1) | 42.87 (n=3, c=3) | 22.87 (n=3, c=3) | 13.67 (n=3) |
| Stage 4 terrain open | — | 0.02 (n=3, c=1) | 0.03 (n=3, c=3) | 0.02 (n=3, c=3) | 0.02 (n=3) |
| Stage 4 geometry read | — | 2.49 (n=3, c=1) | 1.43 (n=3, c=3) | 0.98 (n=3, c=3) | 0.91 (n=3) |
| Stage 4 process wall | — | 80.85 (n=3, c=1) | 45.86 (n=3, c=3) | 25.51 (n=3, c=3) | 16.34 (n=3) |
| `all` end to end (process wall) | 525.89 | 121.58 (n=3, c=2) | 68.31 (n=3, c=3) | 40.77 (n=3, c=3) | 27.94 (n=3, c=2) |
| `all`: geometry read | — | 0.42 | 0.40 | 0.38 | 0.38 |
| `all`: terrain open | — | 0.07 | 0.07 | 0.07 | 0.07 |
| `all`: stage1 | 105.35 | 31.65 | 18.67 | 10.95 | 7.38 |
| `all`: stage2 | 1.71 | 0.77 | 0.80 | 1.11 | 1.51 |
| `all`: stage3 | 21.08 | 7.50 | 4.77 | 2.31 | 1.52 |
| `all`: stage4 | 388.93 | 79.07 | 40.61 | 23.47 | 14.26 |
| `all`: write | — | 1.78 | 1.78 | 1.79 | 1.80 |
| Stage 3 (dump, min of 3 per run) | 21.08 | 7.64 | 4.47 | 2.05 | 1.22 |

**workstream-h-all** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| `all` end to end (process wall) | 525.89 | 119.51 (n=3) | 64.28 (n=3) | 36.51 (n=3) | 24.18 (n=3) |
| `all`: geometry read | — | 0.42 | 0.38 | 0.39 | 0.38 |
| `all`: terrain open | — | 0.07 | 0.07 | 0.07 | 0.07 |
| `all`: stage1 | 105.35 | 31.59 | 17.08 | 9.59 | 6.49 |
| `all`: stage2 | 1.71 | 0.61 | 0.38 | 0.29 | 0.27 |
| `all`: stage3 | 21.08 | 7.49 | 4.53 | 2.82 | 1.29 |
| `all`: stage4 | 388.93 | 77.31 | 39.61 | 21.20 | 13.23 |
| `all`: write | — | 1.73 | 1.72 | 1.72 | 1.72 |

