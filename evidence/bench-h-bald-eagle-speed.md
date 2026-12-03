### bald-eagle

**baseline-g** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| Stage 1 loop | — | 0.27 (n=3) | 0.15 (n=3) | 0.10 (n=3) | 0.08 (n=3) |
| Stage 1 terrain open | — | 1.07 (n=3) | 1.04 (n=3) | 1.04 (n=3) | 1.04 (n=3) |
| Stage 1 geometry read | — | — | — | — | — |
| Stage 1 process wall | — | 1.87 (n=3) | 1.82 (n=3) | 1.84 (n=3) | 1.72 (n=3) |
| Stage 2 (native-compatible), total | — | 0.37 (n=3) | 0.29 (n=3) | 0.26 (n=3) | 0.24 (n=3) |
| Stage 2 (corrected), total | — | 0.37 (n=3) | 0.32 (n=3) | 0.27 (n=3) | 0.26 (n=3) |
| Stage 4 loop | — | 2.13 (n=3) | 1.12 (n=3) | 0.61 (n=3) | 0.48 (n=3) |
| Stage 4 terrain open | — | 1.05 (n=3) | 1.03 (n=3) | 1.03 (n=3) | 1.02 (n=3) |
| Stage 4 geometry read | — | — | — | — | — |
| Stage 4 process wall | — | 3.41 (n=3) | 2.36 (n=3) | 1.90 (n=3) | 1.91 (n=3) |

**workstream-h** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| Stage 1 loop | — | 0.29 (n=3) | 0.17 (n=3) | 0.11 (n=3) | 0.10 (n=3) |
| Stage 1 terrain open | — | 0.06 (n=3) | 0.05 (n=3) | 0.06 (n=3) | 0.06 (n=3) |
| Stage 1 geometry read | — | 0.02 (n=3) | 0.02 (n=3) | 0.02 (n=3) | 0.02 (n=3) |
| Stage 1 process wall | — | 1.55 (n=3) | 1.47 (n=3) | 1.52 (n=3) | 1.55 (n=3) |
| Stage 2 (native-compatible), total | — | 0.26 (n=3) | 0.20 (n=3) | 0.17 (n=3) | 0.15 (n=3) |
| Stage 2 (corrected), total | — | 0.26 (n=3) | 0.20 (n=3) | 0.15 (n=3) | 0.15 (n=3) |
| Stage 4 loop | — | 1.81 (n=3) | 0.94 (n=3) | 0.49 (n=3) | 0.40 (n=3) |
| Stage 4 terrain open | — | 0.04 (n=3) | 0.04 (n=3) | 0.04 (n=3) | 0.04 (n=3) |
| Stage 4 geometry read | — | 0.05 (n=3) | 0.05 (n=3) | 0.05 (n=3) | 0.05 (n=3) |
| Stage 4 process wall | — | 2.02 (n=3) | 1.47 (n=3) | 1.54 (n=3) | 1.68 (n=3) |
| `all` end to end (process wall) | — | 2.68 (n=3) | 1.52 (n=3) | 1.52 (n=3) | 1.65 (n=3) |
| `all`: geometry read | — | 0.02 | 0.02 | 0.02 | 0.02 |
| `all`: terrain open | — | 0.06 | 0.05 | 0.06 | 0.06 |
| `all`: stage1 | — | 0.30 | 0.18 | 0.13 | 0.10 |
| `all`: stage2 | — | 0.20 | 0.15 | 0.10 | 0.09 |
| `all`: stage3 | — | 0.33 | 0.17 | 0.09 | 0.07 |
| `all`: stage4 | — | 1.70 | 0.88 | 0.44 | 0.27 |
| `all`: write | — | 0.02 | 0.02 | 0.02 | 0.02 |

**workstream-h-all** (inputs on D: local), seconds, median per cell (n = runs; c = contended runs):

| Stage | Native | 1 thr | 2 thr | 4 thr | 8 thr |
|---|---:|---:|---:|---:|---:|
| `all` end to end (process wall) | — | 2.81 (n=3) | 1.58 (n=3) | 1.61 (n=3) | 1.75 (n=3) |
| `all`: geometry read | — | 0.02 | 0.02 | 0.02 | 0.02 |
| `all`: terrain open | — | 0.06 | 0.06 | 0.06 | 0.06 |
| `all`: stage1 | — | 0.30 | 0.18 | 0.11 | 0.09 |
| `all`: stage2 | — | 0.21 | 0.15 | 0.11 | 0.10 |
| `all`: stage3 | — | 0.33 | 0.17 | 0.09 | 0.06 |
| `all`: stage4 | — | 1.82 | 0.95 | 0.48 | 0.29 |
| `all`: write | — | 0.02 | 0.02 | 0.02 | 0.02 |

