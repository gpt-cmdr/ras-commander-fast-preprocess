# Validation record

This record lists every case against which the Rust 2D geometry preprocessing engine (`ras-preprocess`) has been compared with native HEC-RAS output, what each comparison covered, the result, and how to repeat it. It is compiled from the defect register [native-defects.md](native-defects.md), the [specification](specification.md), the [oracle catalog](../oracles/README.md), the committed evidence under [evidence/](../evidence/) and `scripts/*/evidence/`, and the Rust integration tests in `crates/*/tests/`. The ras-commander harness runs in were reported by the maintainer; their records are not in this repository.

RAS Commander and this engine are independent open source work. They are not affiliated with, endorsed by, or supported by the U.S. Army Corps of Engineers Hydrologic Engineering Center (HEC). "Native" below means output written by an installed HEC-RAS release, run through RAS Commander APIs. A bitwise match certifies that the engine writes the same geometry property tables as that HEC-RAS release for that input. It is not a hydraulic validation of the model, and it carries no claim about calibration or engineering acceptability.

**State of the engine at the time of writing:** branch `feat/rust-preprocessor-stages-1-4` at `511fcb9` (workstream X, 2026-11-29), updated for the D-4 one-mask rule, `ga-full` and the X case count of the same day, for the geometry scope check, for the local-disk D-5 default (2026-11-30), and for workstream R2 (2026-12-01, branch `feat/2d-residuals`; status): ELC face 49594 closed, the D-4 rule at every worker count, roughness-region membership, and the D-2 correction. Numbers are copied from the records named in each row. Where records disagree, or a record is missing says so.

## Contents

1. [Summary](#1-summary)
2. [Method](#2-method)
3. [Real and example models](#3-real-and-example-models)
4. [Controlled cases by workstream](#4-controlled-cases-by-workstream)
5. [HEC-RAS 7.0.2 qualification](#5-hec-ras-702-qualification)
6. [Native HEC-RAS defects and how the engine treats them](#6-native-hec-ras-defects-and-how-the-engine-treats-them)
7. [Known residual differences and open items](#7-known-residual-differences-and-open-items)
8. [Coverage gaps](#8-coverage-gaps)
9. [ras-commander harness runs](#9-ras-commander-harness-runs)
10. [Conflicts and missing records](#10-conflicts-and-missing-records)
11. [Reproduction reference](#11-reproduction-reference)
12. [1D cross-section HTAB research](#12-1d-cross-section-htab-research)
13. [1D storage areas, structures and solver connectivity (workstream S2)](#13-1d-storage-areas-structures-and-solver-connectivity-workstream-s2)
14. [S1. 2D-structure connectivity tables](#s1-2d-structure-connectivity-tables)

## 1. Summary

The case catalog contains **126 cases**, including **29 real or example-project
geometries**, **83 controlled 2D cases**, four solver cases, and 10 RAS Commander
harness cases. Subsequent qualification reruns reuse the case identifiers.
Production admission covers 25 of the 29 real and example geometries. This
includes 20 pure-2D or pipe cases, three Bald Eagle storage-area and 2D cases,
and two Muncie mixed-river cases in 7.0.2.

Summary of the 29 real and example 2D geometries:

- **Scope-accepted without overrides (26 models):**
  - **19 verified bitwise** across all validated 2D tables (`RM-01`, `RM-02`, `RM-05`–`RM-10`, `RM-11` Bald Eagle `g01`, `RM-12`, `RM-13`, `RM-17`, `RM-18` Bald Eagle `g12`, `RM-19` Bald Eagle `g13`, `RM-22`–`RM-26`, where `RM-25` Davis `g02` is scope-accepted after 7.0.2 conversion and `RM-11`/`RM-18`/`RM-19` are scope-accepted in 7.0.1 and 7.0.2 under `#5` mixed SA + 2D scope with `Geometry/Storage Areas/Polygon Area` bitwise and `g12` `p19` solver handoff bitwise).
  - **2 verified mixed-river write-backs and solver handoffs** (7.0.2 Muncie g02 and g04).
  - **1 verified bitwise on one native 7.0.1 run with a 1-face native N-2 tie difference on a second native run** (`RM-27` `DMF2 g01`).
  - **1 with a native-defect exception** (`RM-04` LWI Vermilion: six L-1 area tables and five centroids against 7.0.1. The 7.0.2 repeats confirm the same race).
  - **2 in-scope FEMA eBFE geometries with incomplete public terrain archives (not part of the full-parity claim):** `RM-28` `LBSG_505 g06` (diagnostic 3-TIFF mosaic: `--stitch-tin-type-id 175` reduces cell-volume diffs from 2,457 to 39 vertical equal-hash seam cells and `--sort legacy` resolves the 6 Stage 1 faces; see `docs/native-defects.md`) and `RM-29` `LBSG_504 g05` (not run).
  - `RM-03` LWI East Louisiana Coastal (`lwi-elc-g03`) is scope accepted for [the completed mixed SA + 2D layout](#33-lwi-east-louisiana-coastal-lwi-elc-g03), including storage-area Infiltration and Percent Impervious.
- **Refused mixed-river geometries (three models):**
  - Bald Eagle g06, g08 and g10 (RM-14 through RM-16). The 2D tables match
    under the validation override, and the default lateral maps now match native.
    Bridge and inline products still gate admission.

"Bitwise" is defined in [§2.2](#22-what-bitwise-means). "All stages" means Stage 1 face profiles and face-point elevations, Stage 2 Manning's n and classification families, Stage 3 face property tables, and Stage 4 cell elevation-volume tables, minima and surface areas.

### 1.1 Real and example models

| ID | Case | Scope | Source | Native | Cells / faces | Result at current engine | Residual | § |
|---|---|---|---|---|---:|---|---|---|
| RM-01 | Scott AFB (`usgs-safb`) | scope-accepted | USGS ScienceBase Silver Creek model, 6.4.1 | 7.0.1 Mapper; 7.0.2 Mapper | 27,957 / 65,501 | bitwise, all stages, both versions | none | [3.1](#31-scott-afb-usgs-safb) |
| RM-02 | Upper Guadalupe 3 (`ebfe-upgu3`) | scope-accepted | eBFE model, 6.3.1 | 7.0.1 Mapper on delivered mesh; 7.0.2 Mapper | 295,111 / 637,473 | bitwise, all 14 datasets | none (native N-2 ties vary between native runs) | [3.2](#32-upper-guadalupe-3-ebfe-upgu3) |
| RM-03 | LWI East Louisiana Coastal (`lwi-elc-g03`) | accepted | LWI Region 6, 6.5 | 7.0.1 Mapper (EnDMC), 7.0.2 Mapper | 53,777 / 121,896 | [33 output datasets](#33-lwi-east-louisiana-coastal-lwi-elc-g03) | Deficit & Constant and percent impervious storage-area associations | [3.3](#33-lwi-east-louisiana-coastal-lwi-elc-g03) |
| RM-04 | LWI Vermilion (EnDMC g09; `lwi-ve-g01`) | scope-accepted | LWI Region 5, 6.4.1 | 7.0.1 and two 7.0.2 Mapper runs | 310,178 / 752,823 | bitwise outside L-1 | L-1 varies the area tables and low-elevation centroids of long faces. D-7 resolves infiltration cell 68803 | [3.4](#34-lwi-vermilion) |
| RM-05 | Cummins 10 m (`cummins-ebfe-701`, `ebfe-cummins10m`) | scope-accepted | greenfield eBFE build, HUC8 12090301, SI | 7.0.1 Mapper (pythonnet and post-PR #895); 7.0.2 Mapper | 194,186 / 429,628 | bitwise, all stages (US conveyance constant) | none | [3.5](#35-cummins-10-m) |
| RM-06 | Cummins 1 m | scope-accepted | greenfield eBFE build, 200 ft mesh, 1 m terrain | 7.0.1 Mapper | 1,519,331 / 3,103,758 | bitwise, all stages | none | [3.6](#36-cummins-1-m) |
| RM-07 | Tickfaw | scope-accepted | eBFE HUC8 08070203, 5.0.3 | 7.0.1 conversion + Mapper | 512,675 / 1,098,094 | bitwise, all stages | none | [3.7](#37-tickfaw) |
| RM-08 | Lake Maurepas (`ebfe-maurepas`) | scope-accepted | eBFE, 5.03 text geometry, meshed by 7.0.1 | 7.0.1 conversion + Mapper | 597,635 / 1,230,433 | bitwise, all stages | none | [3.8](#38-other-ebfe-models) |
| RM-09 | Amite WA2 (`ebfe-amite-wa2`) | scope-accepted | eBFE HUC8 08070202, 5.0.3 | 7.0.1 plan compute only | 140,893 / 295,178 | bitwise, all stages | none | [3.8](#38-other-ebfe-models) |
| RM-10 | Bald Eagle g09 (`bald-eagle-701`, `be-g09`) | scope-accepted | HEC-RAS example project BaldEagleCrkMulti2D, 6.2 | 7.0.1 plan compute and Mapper; 7.0.2 Mapper and plan compute | 19,597 / 37,594 | bitwise, all stages, both versions | none | [3.9](#39-bald-eagle-dam-break-geometries) |
| RM-11, RM-18, RM-19 | Bald Eagle g01, g12, g13 | scope-accepted (mixed SA + 2D, `#5`) | same example project | 7.0.1 and 7.0.2 conversion + Mapper (`g12` `p19` plan compute) | 4,026–89,879 cells | bitwise, all 2D stages + `Polygon Area` in 7.0.1 and 7.0.2; `g12` `p19` solver handoff bitwise | none | [3.9](#39-bald-eagle-dam-break-geometries) |
| RM-12, RM-13, RM-17 | Bald Eagle g02, g03, g11 | scope-accepted | same example project | 7.0.1 conversion + Mapper | 4,026–28,449 real cells | bitwise, all stages (g03 since workstream S) | none | [3.9](#39-bald-eagle-dam-break-geometries) |
| RM-14–RM-16 | Bald Eagle g06, g08, g10 | refused (override) | same example project | 7.0.1 conversion + Mapper | 4,785–15,399 cells | bitwise 2D tables under override | none (1D reach, cross sections, bridges, laterals, inline structures refused by scope guard) | [3.9](#39-bald-eagle-dam-break-geometries) |
| RM-20 | Muncie g02 | scope-accepted in 7.0.2 | HEC-RAS example project Muncie, 6.3b | 7.0.1; 7.0.2 Mapper and plan compute | 5,765 / 11,164 | bitwise 2D tables in both versions; byte-identical mixed write-back and solver handoff in 7.0.2 | 7.0.1 mixed write-back remains guarded | [3.10](#310-muncie) |
| RM-21 | Muncie g04 | scope-accepted in 7.0.2 | same, user Manning's n regions | 7.0.1; 7.0.2 plan compute | 5,765 / 11,164 | byte-identical mixed write-back and solver handoff in 7.0.2, including 8/8 region datasets | 7.0.1 Internal Cells matches within-bin membership | [3.10](#310-muncie) |
| RM-22 | Weise (`weise-701`, `weise-g08`) | scope-accepted | HEC-RAS example project Weise_2D, SI | 7.0.1 plan compute and Mapper (6.6 archive not comparable) | 3,073 / 5,599 | bitwise, all stages, against either producer with its sort | none | [3.11](#311-weise) |
| RM-23 | Ether Hollow (`ether-hollow-701`) | scope-accepted | retained 7.0.1 debris-flow fixture | 7.0.1 archive and Mapper replay | 10,647 / 20,797 | bitwise, all stages; solver run bitwise | none | [3.12](#312-ether-hollow) |
| RM-24 | Chippewa_2D g01 | scope-accepted | HEC-RAS example project, 6.4; Composite LC, Multiple Face Mann n, sediment | 7.0.1 (11 native runs for layer lookup) | 433 / 814 | bitwise as shipped | none | [3.13](#313-chippewa_2d) |
| RM-25 | Davis g02 | scope-accepted (7.0.2); refused as delivered (6.7b5) | HEC-RAS example project DavisStormSystem, 6.7b5 | 7.0.1 (2D); 7.0.2 (converted, 2D + pipes) | 2,977 / 5,590 (2 areas) | bitwise (2D and 7.0.2 pipes) | none once converted to 7.0.2 (delivered 6.7b5 refused by pipe File Version rule) | [3.14](#314-davis) |
| RM-26 | Texas eBFE C (`DMF3 g01`, HUC8 `12050004`) | scope-accepted | public FEMA eBFE S3 (`12050004`), 1 2D/2D connection | 7.0.1 Mapper (`n=3`, win-bench-a) | 440,086 real cells | bitwise, 17/17 datasets | none | [benchmark](benchmarks/2026-12-04-thread-scaling.md) |
| RM-27 | Texas eBFE D (`DMF2 g01`, HUC8 `12050004`) | scope-accepted | public FEMA eBFE S3 (`12050004`), 4 2D/2D connections, clone terrain mod | 7.0.1 Mapper (win-ref-a; `n=3` win-bench-a) | 460,815 real cells / 979,858 faces | bitwise 17/17 on win-ref-a native; win-bench-a native differed on 1/979,858 faces (2/188.6M profile floats, max 2.4e-4 ft; 1 centroid, 7.2e-4 ft) | native N-2 binary32 station-tie nondeterminism between native runs | [benchmark](benchmarks/2026-12-04-thread-scaling.md) |
| RM-28 | Texas eBFE Area A (`LBSG_505 g06`, HUC8 `12070205`) | scope-accepted (incomplete public terrain archive) | public FEMA eBFE archive `12070205_Models.zip` (omits original `Terrain.hdf` and 3 mod layers); diagnostic 3-TIFF 10 ft HDEM mosaic | 7.0.1 Mapper on diagnostic 3-TIFF mosaic (win-ref-a) | 295,350 / 663,778 | excluded from `0.1.0` benchmark; diagnostic 3-TIFF mosaic under default `K(9)` / `--sort introsort` differed on `2,457` cell-volume curves and `6` Stage 1 faces (`2,685` N-3 order-sensitive cells across 203,468 stitch triangles) | `--stitch-tin-type-id 175` reduces cell-volume diffs to `39` vertical equal-hash seam cells (`295,311/295,350`, 99.987%; `295,350/295,350` minima & surface area); `--sort legacy` resolves the `6` Stage 1 faces (`663,778/663,778`, 100% bitwise); original terrain + mods absent from public archive | [benchmark](benchmarks/2026-12-04-thread-scaling.md), [native-defects.md](native-defects.md) |
| RM-29 | Texas eBFE Area B (`LBSG_504 g05`, HUC8 `12070205`) | scope-accepted (incomplete public terrain archive; not run) | public FEMA eBFE archive `12070205_Models.zip` (omits original `Terrain.hdf` and mod layers) | not run | — | excluded from `0.1.0` benchmark; not run (not included in parity claim) | original terrain + mods absent from public archive | [benchmark](benchmarks/2026-12-04-thread-scaling.md) |

### 1.2 Controlled cases

| ID | Workstream | Cases | Base | Native | Result at last record | § |
|---|---|---:|---|---|---|---|
| CB | B | 7 Stage 2 fixtures (`base`, `clc`, `mfn`, `both`, `dc`, `ga-full`, `ga-full-clc`) | Bald Eagle g09 | 7.0.1 Mapper, plus 7.0.2 for `both` | Default follows local `both` oracles. Archived H: `both` is the opt-in reference | [4.1](#41-workstream-b-stage-2-fixtures) |
| CJ | J | 2 variants (`be-g01-clcmfn`, `be-g09-clcmfn`) | Bald Eagle g01, g09 | 7.0.1 | bitwise (g01 since the one-mask D-4 rule, 2026-11-29; native reruns at 1, 2, 4, 8 workers identical) | [4.2](#42-workstream-j-composite-lc-and-multiple-face-mann-n-variants) |
| CK | K | 27 | Muncie g02, Bald Eagle g09 | 7.0.1 Mapper | bitwise (20 in the K/L regression set; 7 only at the K binary) | [4.3](#43-workstream-k-terrain-modifications) |
| CL | L | 7 controlled + 16 transplants | Muncie g02 | 7.0.1 Mapper (7.0.2 for the systems cases) | bitwise | [4.4](#44-workstream-l-modifications-crossing-faces) |
| CO | O | 8 | Muncie g02, Bald Eagle g09 | 7.0.1 Mapper, 2 runs each; 7.0.2 | bitwise (since R) | [4.5](#45-workstream-o-spatial-index-order) |
| CP | P, R, S | 8 control-point cases | Muncie (thinning 0) | 7.0.1 Mapper | bitwise, except native nondeterminism in `q_1100_after` | [4.6](#46-workstreams-p-r-s-levee-control-points) |
| CT | T | 2 (two-area region; 120 ft land cover) | Bald Eagle g11, g09 | 7.0.1 Mapper and plan compute | g11 2D tables bitwise. lc120 bitwise with D-8 | [4.7](#47-workstream-t-region-scope-and-coarse-land-cover) |
| CW | W | 3 (`w_rot`, `w_edge`, `w_multi`) | Muncie g02 | 7.0.2 Mapper, 2 runs each | bitwise | [4.8](#48-workstream-w-rotated-ellipses) |
| D1 | D1 | 5 geometry and plan pairs, 4 constructed geometries (6 runs), 12 S2 geometries | Bridge Hydraulics, Bald Eagle Creek, Junction Hydraulics, Beaver Creek obstruction, West Fork Calcasieu; round-3, round-4, round-5 (two runs) and round-6 (two runs) constructed Junction Hydraulics g03; inline, lidded, pilot and end-walled S2 fixtures | 7.0.2, 2 runs each (constructed: 1 run each) | Since the round-6 rules, every computed element of every fixture is bitwise and nothing is pinned: closed lids (Orleans, 284 sections) and pilot channels (Canal, 66) are computed; Canal writes every table; partial lids, soffits touching the ground and Manning's n Calibration's 6 obstruction layouts stay refused; write-back and HEC-RAS checks as before | [4.11](#411-d1-cross-section-hydraulic-property-tables) |
| B1 | B1 | 15 unsteady stock geometries and Kentwood controls | Bridge Hydraulics, Junction Hydraulics, and the unsteady corpus | 7.0.2 Windows | Kentwood stock and the 90% control match complete geometry and solver outputs; supported through the one-reach flat-soffit scope | [12.1](#121-b1-bridge-family-of-curves) |
| SV | A, F, PR #6 | 4 solver runs (`SV-01`–`SV-04`) | Ether Hollow p01, Bald Eagle p03, Scott AFB p07 | 7.0.1 (all 4) & 7.0.2 (`SV-04`) plan compute | results bitwise with native tables | [4.10](#410-solver-handoff-workstreams-a-and-f) |
| CR | R2 | 3 (`be-g02-clc`, Muncie g04 7.0.2 regions, `be701-ga-starter` input) plus 20 D-4 worker runs on `clc`, g01, g02 | Bald Eagle g02, g09, g01; Muncie g04 | 7.0.2 Mapper and plan-compute preprocess | D-4 rule bitwise with all 20 runs; regions 7/8 bitwise; D-2 correction behaviour | [4.12](#412-workstream-r2-d-4-workers-regions-d-2) |
| H | ras-commander harness | 5 runs | Muncie g02 | 7.0.1, 7.0.2 | equivalent verdict in all 5 | [9](#9-ras-commander-harness-runs) |

### 1.3 Geometry scope

Since 2026-11-29 the engine refuses geometry with unqualified components (exit code 3; [README, Geometry scope](../README.md#geometry-scope)). The scope guard qualifies 2D/2D connections (their own `2DBR *` and `Default Weir Connectivity` tables are kept as stored and checked by `structures`, [S1](#s1-2d-structure-connectivity-tables)); since 2026-11-30 pipe networks, conduits and nodes in HEC-RAS 7.0.2 ([P1](#p1-pipe-networks)); river reaches, cross sections and junctions in 1D-only HEC-RAS 7.0.2 geometry ([D1](#411-d1-cross-section-hydraulic-property-tables)); since 2026-12-01 storage areas, lateral structures and SA/SA connections in the same 1D-only scope ([S2](#13-1d-storage-areas-structures-and-solver-connectivity-workstream-s2)) and pump stations inside a 7.0.2 pipe geometry; and since 2026-12-05 (issue #2) mixed Storage Area + 2D geometries without 1D river reaches in HEC-RAS 7.0.1 and 7.0.2 (`all` computes the 2D tables and `Geometry/Storage Areas/Polygon Area`, keeping authored storage curves, `Default Weir Connectivity`, and `GeomPreprocess` as stored, and refusing storage-area association tables outside the [qualified layout](#33-lwi-east-louisiana-coastal-lwi-elc-g03), unsupported storage modes, and SA connections with culverts, `Use RC Family` rating families, or bridge modes with `reason: "sa-2d-refused"`, subject to the [single storage-to-2D weir exception](#storage-connection-and-internal-2d-bridge-rating-families)). A pipe component under any other File Version is refused with reason `pipe-network-file-version`, even under the validation override. Bridges outside the [qualified flat-soffit layout](#flat-soffit-bridge-preprocessing), unqualified culvert layouts, multiple openings, and pump stations outside qualified 7.0.2 pipe and 1D-only layouts are refused by default. The 1D-only 7.0.2 scope includes inline weirs and gated spillways without a separate rating family. The [1D culvert qualification](#122-c1-culvert-family-of-curves) covers the supported 7.0.2 unsteady layouts. See [native inline examples](#inline-weirs-and-gated-spillways). See [Mixed topology diagnostics](#mixed-topology-diagnostics) for the qualified mixed-river layout.

| Scope | Cases | Components found |
|---|---|---|
| in scope | Scott AFB, Upper Guadalupe 3, LWI Vermilion, Cummins 10 m and 1 m, Tickfaw, Lake Maurepas, Amite WA2, Weise, Ether Hollow, Chippewa; Bald Eagle g02, g03, g09, g11; Texas eBFE `DMF3 g01`, `DMF2 g01`, `LBSG_505 g06`, `LBSG_504 g05`; the CB, CT and Bald Eagle K/O cases (g09, g11) | none, or 2D/2D connections only (Scott AFB 37, Vermilion 615, Amite WA2 2, Bald Eagle g02 2, g03 11, g09 1, g11 1, `DMF3 g01` 1, `DMF2 g01` 4) |
| in scope (mixed SA + 2D) | Bald Eagle g01 (and `be-g01-clcmfn`), g12, g13 | 1 storage area, 1 SA/2D connection (g01, g13: and 3 2D/2D); 2D tables (Stages 1–4) and `Geometry/Storage Areas/Polygon Area` bitwise in both 7.0.1 and 7.0.2; guarded `scripts/hdf_writeback.py` byte-identical on all 6 HDFs; `BaldEagle g12` (`p19`) solver handoff accepted (`Mesh property tables are current`) with 138/138 unsteady output datasets bitwise in both 7.0.1 and 7.0.2 |
| accepted (mixed SA + 2D) | LWI ELC (RM-03) | 2 storage areas with Infiltration and Percent Impervious associations, 39 SA/2D connections and 45 2D/2D connections |
| refused | Bald Eagle g06, g08, g10 | a 1D reach (192, 89, 69 cross sections), bridges, lateral structures, storage areas; g06 and g08 an inline structure, g06 an SA/2D connection |
| in scope (mixed river, 7.0.2) | Muncie g02 and g04 | 1 river reach, 61 cross sections, 2 weir-only lateral structures |
| refused | Davis g02 (RM-25), as delivered (`HEC-RAS 6.7 Beta 5 Development`) | 1 pipe network, 132 conduits, 133 nodes, 1 pump station: refused by the 7.0.2 pipe label rule. Converted to 7.0.2 (P1), in scope, pump station included (2026-12-01) |
| in scope (pipes) | BeaverLake g01 converted to 7.0.2 (P1) | 1 pipe network, 16 conduits, 17 nodes |
| refused | USGS Ithaca (not validated) | 6 river reaches, 168 cross sections, 2 junctions, 19 bridges, 9 lateral structures |

The recorded 2D-table results of the refused cases stand, and the tests reproduce them under `--allow-unqualified-component` (validation only): `terrain_mods` allows the Muncie components. `stage2_corrections` runs `be-g01-clcmfn` without any component override. `scope` (cli) asserts the components and the refusal on the example geometries of a local work folder and that the in-scope oracles above are not refused. Historical RAS Commander harness runs used the component override for mixed-river inputs.

## 2. Method

### 2.1 Native oracle procedure

**Frozen geometry ledger.** Use the case manifest in the [native oracle catalog](../oracles/README.md#verify-a-retained-copy), or capture a manifest for a new reference using the catalog procedure. Record the verified native `*.g##.hdf` SHA-256 there and reuse that file for both sides of the comparison. Before comparing property tables, check the shape, dtype, and ordered bytes of the cell-center coordinates, face-point coordinates, and cell-face and face-point connectivity in each prepared input against the reference. [Full array list and RAS Commander comparison](https://rascommander.info/ras/mesh-reproducibility/#compare-ordered-topology-arrays)

Every native table used here was produced through RAS Commander. `Ras.exe` and `RasProcess.exe` were never called directly ([AGENTS.md](https://github.com/gpt-cmdr/ras-commander/blob/main/AGENTS.md) "RAS Commander First").

| Producer | RAS Commander call | Used for |
|---|---|---|
| Mapper recompute ("Mapper") | `RasMap.recompute_property_tables(prj, g##, hecras_version=...)` on a fresh copy of the geometry HDF, in an isolated RAS Mapper worker with `COMPlus_ThreadPool_ForceMinWorkerThreads = ForceMaxWorkerThreads = 1` (`rasmapper_host_environment(1)`) | most oracles from workstream J on |
| Plan-compute geometry preprocess ("PC") | `init_ras_project(..., "7.0.1")` then `GeomPreprocessor.run_geometry_preprocessor(plan)` | converting 5.x/6.x models to 7.0.1; the J PC oracles; fresh 7.0.2 HDFs (workstream U) |
| Legacy cache invalidation | `GeomPreprocessor.invalidate_legacy_geometry_hdf_preprocessor_cache` (backup first, acknowledged) before a Mapper recompute | Upper Guadalupe 3 (delivered 6.3.1 HDF) |
| Controlled-case writer | `RasTerrainModWriter` (workstream K), `scripts/terrain_mods_l/mkcase.py` (chunked storage; oracle in a fresh process) | K, L, O, P, R, S, W cases |
| Stage 2 fixture author | `GeomStorage.set_2d_flow_area_settings`, `RasMap.add_infiltration_layer`, `RasMap.associate_geometry_layers`, `HdfInfiltration.set_infiltration_sidecar_parameters`, then PC and Mapper | the B fixtures (`scripts/stage2_fixtures.py`) |
| Solver | `RasCmdr.compute_plan(dest_folder=..., force_rerun=True)` | |

Notes on the producers that affect comparison:

- **Sort.** The Stage 1 profile sort is unstable at equal stations, and the .NET sort algorithm depends on the host's target framework. Oracles made through RAS Commander's pythonnet recompute before ras-commander PR #895 (merged 2026-11-24) use the legacy quicksort and need `--sort legacy` (Ether Hollow replay, Cummins 10 m and Cummins 1 m replays, Tickfaw, the fresh Weise Mapper runs). Plan-compute products and every recompute after PR #895 use introsort, the default (rc-sort-order-fix.md).
- **Worker pool.** All oracles were made with the 1-worker managed pool. Native output varies under the default .NET pool (N-2) and in some runs under the managed pool (N-1, and the Upper Guadalupe ties in workstream U); see
- **Native-vs-native.** On every model converted in workstream J, the Mapper and PC producers wrote byte-identical tracked datasets (`native_mapper_vs_pc` empty). On Weise before PR #895 they differed in 32 face endpoints.
- **File Version.** A Mapper recompute does not update the root `File Version` label; only the plan-compute writer stamps it. A file's label therefore does not identify the release that computed its tables, and receipts record the runtime instead.
- **Terms of use.** HEC-RAS 7.0.2's Terms and Conditions for Use were accepted through `RasTcu.accept(ras_version="7.0.2")` before the first 7.0.2 `Ras.exe` launch, under the maintainer authorization of 2026-09-11 (status before `accepted=False, no-vb6-subtree`, after `accepted=True`). For 7.0.1, `RasTcu.status` was already `accepted=True` and no acceptance action was taken.

### 2.2 What "bitwise" means

A dataset is bitwise when it has the native name, dtype and shape and every stored element has the native bit pattern. Ragged tables (`Faces Profile`, `Faces Area Elevation`, `Cells Volume Elevation`) are compared per face or cell: the row count from `Info` and every value of the row must match, so an inserted point is not counted as a shift of every later row. NaN must carry the native bit pattern: ghost-cell minima hold .NET `float.NaN`, not `0x7FC00000` (workstream C). Signed zero counts. Where a dataset is not bitwise, the tools report rows differing, maximum |Δ|, maximum ulp (binary32) and, for ragged rows, the maximum difference between the two curves (`scripts/terrain_mods_l/accept.py`, `scripts/endmc_p/fullcmp.py`).

File bytes are not compared: HDF5 layout, chunking and timestamps differ by writer ([specification.md](specification.md), "Resource and correctness contract"). Two file-level identities are recorded instead:

- **Write-back identity.** Native-compatible Rust products written into a staged `.g##.hdf` by `scripts/hdf_writeback.py` left the file byte-identical on Ether Hollow g01 (10 of 92 datasets written), Bald Eagle g09 (18 of 136) and Bald Eagle `clc` (18).
- **Bundle identity.** The SHA-256 of every raw dataset file of an `all --out` bundle, across builds, thread counts and platforms (workstreams I and X).

**Tolerance.** The acceptance target is bitwise against the pinned native oracle and across Rust thread counts ([specification.md](specification.md)). The Stage 3 test admits 1 ulp for the default `powf` build (`crates/ras-preprocess-core/tests/native_parity.rs`), but no fixture needed it: every Stage 3 comparison was 0 ulp. Workstreams L and M used 0.01 ft as an interim bar for modification work; every difference above it was closed in M, and the residual ulps in N and R. Long faces (more than 1,000 profile points) are the stated exception: native integrates them in a racy loop (L-1), so they are qualified against an independent binary64 serial reference and across thread counts (`crates/ras-preprocess-core/tests/long_faces.rs`).

### 2.3 Which tables are compared

| Comparison | Datasets per 2D area | Used in |
|---|---|---|
| `all --compare` | S1: `Faces Profile Info/Values`, `FacePoints Elevation`; S2: `Cells Center Manning's n` and, since workstream P, every Stage 2 family array (parameters, cell and face classifications, `Properties`), listing native family datasets Rust did not produce; S3: `Faces Area Elevation Info/Values`, `Faces Minimum Elevation`, `Faces Low Elevation Centroid`; S4: `Cells Volume Elevation Info/Values`, `Cells Minimum Elevation`, `Cells Surface Area` | every workstream from H |
| Bundle against native (`validation_sweep.compare_bundle`) | every dataset of the `all --out` bundle: 12 without classification families (the 12 listed above), 17 on Upper Guadalupe 3, 20 on Bald Eagle g09 and ELC, 23 on `ga-full-clc` | J, K, U, V, W, X |
| Acceptance (`accept.py`, `fullcmp.py`) | the 9 tables `Faces Profile`, `Faces Area Elevation`, `Cells Volume Elevation`, `FacePoints Elevation`, `Faces Minimum Elevation`, `Faces Low Elevation Centroid`, `Cells Minimum Elevation`, `Cells Surface Area`, `Cells Center Manning's n`; 14 with SCS infiltration (Upper Guadalupe 3), 18 on ELC | L to T |
| Native against native (`scripts/qual_702/qual702.py compare_hdf`) | every dataset under `Geometry/2D Flow Areas/<area>`, topology included: 28 without infiltration, 34–37 with | U |
| ras-commander harness (`validate_rust_equivalence`) | 28 datasets on Muncie g02 | |

Stage-isolated tests (Stage 1, 3 and 4 parity) feed each stage the native output of the stage before. `all --compare` feeds each stage the Rust output of the stage before, so no native Stage 1–4 product is an input; workstreams H and I use it as the end-to-end gate.

### 2.4 Determinism

- **Rust across threads.** Stage 1 and Stage 4 at 1, 2, 4 and 8 threads, Stage 3 at 1/2/4/8 (workstreams A, C, D, G), `all` at 1 and 8 threads (I), the K/L/O fixture tests at 1, 4 and 8 threads, and the D-4 native rule at 1–4 stated RAS Mapper workers (X) give identical output.
- **Rust across platforms.** Every raw bundle dataset is byte-identical between the Windows build and the Linux build (`x86_64-unknown-linux-gnu`, `rust:1.99.1-bookworm` image) on Bald Eagle, Cummins 10 m, Tickfaw and Cummins 1 m.
- **Native repeats.** Stage 2 fixtures: run 1 and run 2 byte-identical in every dataset and non-volatile attribute (`evidence/stage2-fixtures/summary.json`). Weise: 3 Mapper and 2 PC runs pairwise identical (A). Tickfaw: 3 one-worker runs identical to each other and to a default-worker run (G). O cases: 2 runs each, identical (O). W cases: 2 runs each, identical in all 28 area datasets (W). 7.0.2: 3 runs of each systems case identical (U). Native nondeterminism found: N-1, N-2, L-1, D-4.

## 3. Real and example models

Oracle root: `FAST_PREPROCESS_ORACLE_ROOT`, default a local work folder (moved from a local work folder on 2026-11-28). The J cases live under `<root>\<case>\`.

### 3.1 Scott AFB (`usgs-safb`)

| Item | Record |
|---|---|
| Source | USGS ScienceBase Silver Creek `SAFB_RAS2D.g01`, authored 6.4.1; terrains copied from the USGS ScienceBase archive |
| Native | 7.0.1 Mapper on the converted mesh, 84 s (`usgs-safb\src\SAFB_RAS2D.g01.L.oracle.hdf`); a repeat and a tolerance-0 recompute (`Lt0`) identical. 7.0.2: 3 Mapper runs, identical to each other and to both 7.0.1 oracles in 28/28 datasets |
| Exercises | 13 modification layers (channels, high ground, bent ground lines, polygon layer `Chan_mods` with control points); 5 terrain sources; clone terrain reached through two HDF5 external links; stitch TIN (2,077 stitch-TIN cells, one order-sensitive: 7808) |
| History | J: 7.0.1 conversion stalled (the clone targets were missing). K: refused. L: 3 faces, 1 face table, cell 7808 (0.096 ft, 134 ft³). M: all but 2 face stations (1 ulp). N: bitwise in all 9 acceptance datasets |
| Result | bitwise in every dataset (`evidence/residuals-n/safb-accept.json`); against 7.0.2 bitwise 12/12 bundle datasets (U, V, W, X) |
| Native variance | 15 native 7.0.1 recomputes: 7 equal to the oracle, 2 with different values on faces and cells crossing `Chan_mods` (115 faces and 71 cells, up to 1.40 ft; 10 faces and 8 cells), 6 stopped in Stage 1 (N-1). S added 4 runs: 3 equal, 1 stopped |
| Reproduce | `cargo test --release -p ras-preprocess-cli --test residuals_m scott_afb_is_bitwise`; `cargo test --release -p ras-preprocess-stage4 --test stitch_order_q scott_afb_cell_7808_is_bitwise` (`RAS_PREPROCESS_Q_SAFB`); `scripts/residuals_n/native_repeat.py` for native repeats |

### 3.2 Upper Guadalupe 3 (`ebfe-upgu3`)

| Item | Record |
|---|---|
| Source | eBFE UPGU3, authored 6.3.1 (Upper Guadalupe eBFE archive) |
| Native | 7.0.1 conversion timed out at 7,200 s (J). Oracle: legacy invalidation (11 datasets) of the delivered 6.3.1 `UPGU3.g01.hdf`, then Mapper, 534 s (`ebfe-upgu3\src\UPGU3.g01.L.oracle.hdf`; label stays `HEC-RAS 6.3.1 September 2022`). 7.0.2: 4 Mapper runs |
| Exercises | 806 RAS Mapper channels (130 without a profile; many bent); SCS infiltration; multi-tile faces with binary32 station ties (477200, 524293, 567582) |
| History | J: release binary ignored the modifications; against the stored 6.3.1 tables 2,424 cells differed, every one within 152 ft of a modification. L: 637,471 / 637,473 faces, cells bitwise. M: face 567582 (tile order) and 618300 (merge state) fixed. N onward: bitwise |
| Result | bitwise in all 14 datasets, Stage 2 included (`evidence/residuals-n/upgu3-accept.json`, `evidence/stage2-r/upgu-fullcmp.json`, workstream T); against 7.0.2 r1 bitwise 17/17 |
| Native variance | N: 2/2 managed-pool runs equal the oracle; 4/4 default-pool runs differ in one tie face each. U: 7.0.2 r2–r4 differ from the oracle on faces 477200 and 567582, and two 7.0.1 control runs on 567582, all under the managed pool (N-2; see item 5) |
| Reproduce | `cargo test --release -p ras-preprocess-cli --test residuals_m upper_guadalupe_stage1_is_bitwise`; `ras-preprocess all <oracle> --compare --threads 6` with `scripts/endmc_p/fullcmp.py` |

### 3.3 LWI East Louisiana Coastal (`lwi-elc-g03`)

| Item | Record |
|---|---|
| Geometry | LWI Region 6 `EC_ELouisianaCoastal.g03`, one 2D flow area (`EC_0101`) with 53,777 cells and 121,896 faces. NAD83(2011) State Plane Louisiana South (FIPS 1702), US survey feet. |
| Storage areas | Two, both `Elev Vol RC`. Both have `Infiltration` and `Percent Impervious` association data. |
| Connections | 39 SA/2D in `Weir/Gate/Culverts` mode (35 from `EC_0101` to Storage Area 1 and 4 to Storage Area 2) and 45 2D/2D (33 `Bridge Opening`, 12 `Weir/Gate/Culverts`). Zero SA/SA connections, culvert groups or enabled `Use RC Family` rows. No 1D reaches, cross sections, junctions or lateral structures. |
| Native references | Retained 7.0.1 EnDMC Mapper recompute A and 7.0.2 Mapper r1, with 7.0.2 r2 as a repeat. All retain the HDF `File Version` value `HEC-RAS 6.5 February 2024`. The producer versions come from the capture records. The earlier J/L 7.0.1 conversion attempt reported “Error generating Mesh”. |
| Exercises | Six terrain modification layers include abutments with control points and boundary elevations, control-point levees with bends, flood-control structures, fill, pump stations and channels. The 2D mesh uses Deficit & Constant infiltration with a virtual-layer dependency, percent impervious and a self-intersecting land-cover polygon (`Water`). |
| History | J first stopped at Stage 2. P identified differences on two levee faces, five Water faces and three cells. R matched the Stage 2 datasets and resolved face 28470. S and T isolated face 49594, whose elevation differed by up to 0.068 ft in `Faces Profile`. R2 resolved it. See the [S comparison](../evidence/faces-s/elc-fullcmp.json) and [R2 receipt](../evidence/residuals-r2/elc-all-compare-r2a.json). |

The earlier engine commit `48455c5` refused the complete geometry with `sa-2d-refused`. The mixed storage area and 2D path now computes the two association groups by sampling each storage-area polygon on a grid of up to 10,000 pixel centers. It emits the class IDs in first-seen order with their fractions and area-weighted parameter values. Infiltration uses the single soils dependency and includes the layer's properties table. The percent impervious association includes both parameter columns from the associated land-cover layer. The writer checks the storage polygon and classification source fingerprints before applying the tables to the existing HDF layout.

The earlier diagnostic override produced a bundle containing only 2D mesh datasets. Each
dataset is counted in the stage that computes it. The bundle tags `FacePoints Elevation` under Stage 4 for write-back.

| 2D mesh stage | 7.0.1 Mapper A | 7.0.2 Mapper r1 |
|---|---|---|
| 1. Face profiles and face-point elevations | `3/3` byte-identical | `3/3` byte-identical |
| 2. Manning’s n and 2D classification families | `9/9` byte-identical | `9/9` byte-identical |
| 3. Face elevation, area and conveyance | `4/4` byte-identical | `4/4` byte-identical |
| 4. Cell elevation and volume | `4/4` byte-identical | `4/4` byte-identical |

All 37 native datasets under `Geometry/2D Flow Areas/EC_0101` match across A, r1 and r2,
including topology and the 20 datasets emitted by the engine. The engine also reports
equality of the 2D `Infiltration/Properties` name and value in its Stage 2 comparison.
The 12 native storage-area association datasets match across A, r1 and r2.

The [strict replay receipt](evidence/elc-sa-associations-replay.json) records **33/33 byte-identical
datasets** for each reference. The count includes 20 2D datasets, 12 storage-area association
datasets, and the storage-area polygon areas. Write-back restored the 13 cleared storage-area
datasets on a disposable r1 copy and verified all 33 bundle datasets after the write. The two
Windows 7.0.2 Mapper repeats and the Windows 7.0.1 Mapper reference required zero new native runs.

The [dataset receipt](evidence/elc-scope-verdict.json) records the oracle filenames,
full SHA-256 values, scope results and per-dataset byte comparisons. The local 7.0.2 r1
reference matches the copy in the retained offload manifest. This check used the
retained references and their terrain, land-cover and infiltration dependencies.

```text
ras-preprocess inspect <oracle.hdf> --samples 0
ras-preprocess all <oracle.hdf> --compare --threads 6 --text-geometry <geometry.g03> --out <strict-bundle>
ras-preprocess inspect <oracle.hdf> --samples 0 --allow-unqualified-component all
ras-preprocess all <oracle.hdf> --compare --threads 6 --text-geometry <geometry.g03> --out <diagnostic-bundle> --allow-unqualified-component all
```

### 3.4 LWI Vermilion

| Item | Record |
|---|---|
| Source | LWI Region 5 `VE_VermilionRiver`, authored 6.4.1. The J archive copy (`lwi-ve-g01`) has no `.g01` text and no land cover raster; the EnDMC copy (g09) is complete |
| Native | EnDMC 7.0.1 Mapper recompute (`RAS_PREPROCESS_ENDMC_VE`), two retained 7.0.2 Mapper recomputes of the same input, and delivered 6.4.1 tables on the same mesh (`lwi-ve-g01`) |
| Exercises | 9 modification layers (`BaBourb_crossings`, `CIDC_Fill`, `CulvertInverts_1/2/3`, `FWB_mod`, `Pier`, `TerrainSmoothing`, `Transitions`); 8 terrain sources; Multiple Face Mann n; infiltration and percent-impervious calibration regions (`Barren Land`, 81,428 + 13 points; `VE_CoupledInflows`); 3,496 stitch-TIN cells, 6 order-sensitive; 8 faces over 1,000 profile points |
| History | P: infiltration 205,623 and impervious 81,025 cells differed until the calibration regions were applied (they are the modeller's input, not placeholders). Q: 4 stitch-TIN cells fixed with K(9). R: infiltration 2,188 → 1 cell; cell 143347 fixed. S: Multiple Face Mann n clip, face tables 26 → 6, centroids 12 → 5 |
| Result | Infiltration parameters are bitwise with D-7. The remaining differences are six `Faces Area Elevation` faces (Manning's n up to 2.09e-5) and five `Faces Low Elevation Centroid` rows (maximum absolute difference 0.2249755859375 ft). [R2b comparison](../evidence/residuals-r2b/fullcmp-ve-r2b.json) |
| Residual | [L-1](native-defects.md#l-1-long-faces-integration-race) accounts for both outputs. The engine reports the eight long faces under `hecras-long-face-integration-race` and uses serial Stage 3 integration. The replay matches the delivered 6.4.1 area tables and centroids for all eight long faces |
| Reproduce | Run `ras-preprocess all <7.0.1-oracle> --compare --out <bundle>`. Compare the bundle's per-area arrays against the retained oracles by dtype, shape and bytes. Use `Faces Area Elevation Info` to map differing curve values to face IDs |

| Comparison | Bitwise Stage 1 profiles | Bitwise Stage 3 area tables | Bitwise Stage 3 centroids |
|---|---:|---:|---:|
| Engine vs. 7.0.1 | 752,823 / 752,823 | 752,817 / 752,823 | 752,818 / 752,823 |
| Engine vs. 7.0.2 repeat 1 | 752,823 / 752,823 | 752,820 / 752,823 | 752,820 / 752,823 |
| Engine vs. 7.0.2 repeat 2 | 752,823 / 752,823 | 752,818 / 752,823 | 752,818 / 752,823 |
| 7.0.2 repeat 1 vs. repeat 2 | 752,823 / 752,823 | 752,817 / 752,823 | 752,817 / 752,823 |

The replay matches 18 of 20 bundle datasets bitwise against each oracle. The two
differing datasets vary only on the six L-1 faces. The 7.0.1 replay also matches the
cell-volume curves, minimum elevations and surface areas for all 310,178 cells.

The 7.0.2 repeats differ on the same six faces in both datasets. The largest absolute
differences are 45.58966064453125 ft² in area and 0.1270751953125 ft in centroid station.
The other 34 area datasets are bitwise, including `Faces Profile Info`,
`Faces Profile Values`, and `Faces Area Elevation Info`. The 7.0.1 centroid differences
are at faces 47150, 233562, 241568, 244975 and 246105. Face 246133 also varies in the
7.0.2 repeats.

### 3.5 Cummins 10 m

| Item | Record |
|---|---|
| Source | Greenfield 2D build for eBFE HUC8 12090301 (895 breaklines, 200 m background and 75 m near-breakline spacing, 10 m terrain, EPSG:26914, NAVD88 m); `RAS_COMMANDER_EBFE_ROOT\12090301\runs\low_detail_20261106\Cummins2D.g01.hdf`. Provisional NLCD 2021 roughness carries no calibration qualification |
| Native | `cummins-ebfe-701-mapper` (pythonnet Mapper replay, legacy sort; a local work folder); J re-oracle with post-PR #895 ras-commander (`ebfe-cummins10m\src\Cummins2D.g01.oracle.hdf`, introsort); a CLB host native runs (I); 7.0.2: 2 Mapper runs, bitwise 28/28 against 7.0.1 |
| Exercises | SI units; the conveyance constant; the sort rule (1,070 faces differ under the wrong sort); largest Stage 4 fixture before G |
| Result | bitwise at every stage: 429,628 faces, 237,819 face points, 194,186 cells, max ulp 0. The default US constant 1.486 is required: with the root-units constant (`--units root`) 56 Stage 3 faces differ, against both producers (J; test `native_mode_defaults_to_us_conveyance_constant`). The retained `low_detail_20261106/Cummins2D.g01.hdf` archive (`HEC-RAS 7.0.1 June 2026`) is a legacy-sort oracle: default introsort differs on the 1,070 tie-order faces while `stage1 --compare --sort legacy` matches all 429,628/429,628 faces and 237,819/237,819 face points bitwise (0 ULP), so mixed-version sweeps need no refusal or engine fix for it |
| Reproduce | `cargo test --release -p ras-preprocess-cli --test cli native_mode_defaults_to_us_conveyance_constant` (`RAS_PREPROCESS_SI_FIXTURE`); Stage 1 and 4 parity tests (`fixtures-c`) |

### 3.6 Cummins 1 m

| Item | Record |
|---|---|
| Source | a local work folder, delivered 7.0.1; 11,760 MB 1 m TIFF; composite land cover layer (but `Composite LC = 0`); SCS infiltration from land cover and soils |
| Native | 7.0.1 Mapper, 1 worker, 3 runs on a CLB host (contended) and 2 on a CLB host (uncontended), all identical on 34 tracked datasets; oracle `Cummins2D.g01.oracle-w1-1.hdf`, manifest [oracles/ebfe-cummins1m-701.json](../oracles/ebfe-cummins1m-701.json) |
| Exercises | scale (3,103,758 faces, 182,084,086 profile points); pyramid levels above 0 (432 cells, first fixture to use them); 20 stitch-TIN cells; SCS families |
| Result | bitwise at every stage, max ulp 0 (G; H, I parity gates; a CLB host `all --compare`); with introsort 291 faces differ (sort discrimination) |
| Reproduce | `python scripts/ebfe_rust.py parity <oracle> <out> --sort legacy`; `ras-preprocess all <oracle> --compare --sort legacy` |

### 3.7 Tickfaw

| Item | Record |
|---|---|
| Source | `<ebfe-root>/Tickfaw_08070203`, authored 5.0.3; legacy `.tif` land cover reference (R-1) |
| Native | 7.0.1 PC conversion (475 s; faces rebuilt 1,103,693 → 1,098,094), then Mapper; 3 one-worker runs identical; oracle a local work folder, manifest [oracles/ebfe-tickfaw-701.json](../oracles/ebfe-tickfaw-701.json) |
| Exercises | 512,675 cells; 40 pyramid-level cells; the legacy raster reference rule (fixed in H: the `.tif` reference resolves to the same-stem `.hdf`) |
| Result | bitwise at every stage, max ulp 0, on the oracle itself since H (G used an `lcref-hdf` copy); with introsort 4 faces differ |
| Reproduce | as Cummins 1 m; `RAS_PREPROCESS_STAGE2_WEISE=<oracle> RAS_PREPROCESS_STAGE2_VARIANTS=weise-701 cargo test --release -p ras-preprocess-terrain --test stage2_parity` for Stage 2 alone |

### 3.8 Other eBFE models

| Case | Source | Native | Result |
|---|---|---|---|
| Lake Maurepas (`ebfe-maurepas`) | `<ebfe-root>/LakeMaurepas_08070204`, 5.03 text geometry meshed by 7.0.1; 2,746 breaklines | 7.0.1 PC (372 s) and Mapper (289 s) | bitwise at every stage, 597,635 cells (J); in every later J regression |
| Amite WA2 (`ebfe-amite-wa2`) | `<ebfe-root>/Amite_08070202/RAS Model/WA2`, 5.0.3; 113 breaklines | PC only (no `.rasmap`, so no Mapper oracle) | bitwise at every stage (J); not in the 19-case J regression set used from M on |
| Bosque, Amite WA1, WA3, WA4, WA5 | eBFE | no oracle: WA1 and WA3 "Error generating Mesh"; WA4, WA5 and Bosque stalled or exceeded the 2 h limit | not validated |

### 3.9 Bald Eagle dam-break geometries

HEC-RAS example project BaldEagleCrkMulti2D, authored 6.2, extracted with `RasExamples.extract_project`. Native: 7.0.1 PC conversion plus Mapper (J). `bald-eagle-701` is the separately retained g09 archive (7.0.1 PC, 18,066 real and 1,531 virtual cells).

| Case | Plans | Areas / cells / faces | Exercises | Result |
|---|---|---|---|---|
| be-g01 | p01, p02 | 1 / 89,879 / 177,301 | 2 terrain sources, stitch TIN, land cover, regions | bitwise, 20 bundle datasets |
| be-g02 | none (cloned plan) | 1 / 30,347 / 59,253 | 7 breaklines, regions | bitwise |
| be-g03 | p05 | 1 / 26,265 / 54,636 | bridges in 2D; faces exactly on a calibration region ring | 2 faces differed in face n (0.04 vs 0.12) until S; bitwise since S |
| be-g06 | p13 | 3 / 4,785 / 8,721 | 3 areas, faces to 1,272 ft | bitwise |
| be-g08 | p15 | 1 / 15,399 / 29,980 | 1D–2D reach connections | bitwise |
| be-g09 (`bald-eagle-701`) | p03, p06 | 1 / 19,597 / 37,594 | SCS infiltration, impervious, regions, 492 stitch-TIN cells | bitwise, 20 bundle datasets; 7.0.2 bitwise 37/37 native, 20/20 bundle |
| be-g10 | p17 | 1 / 5,679 / 10,937 | 2D-to-1D | bitwise |
| be-g11 | p18 | 2 / 5,198 / 9,581 | 2D-to-2D, faces to 1,550 ft | bitwise |
| be-g12 | p19 | 1 / 4,026 / 7,461 | SA-to-2D | bitwise |
| be-g13 | p04 | 1 / 15,503 / 30,307 | 2D levee structure | bitwise |

The `bald-eagle-701` archive was the first Stage 1–4 fixture: Stage 1 bitwise including 3 stitch-TIN faces (D), Stage 3 bitwise and discriminating the conveyance constant (20 faces differ with 1.0; A), Stage 4 bitwise on all 19,597 cells after the stitch TIN port (cells 15173 and 15216 differed before; C, F).

Reproduce: `scripts/validation_sweep.py` (steps `prep`, `oracle`, `rust`); `scripts/residuals_m/regress.py --j`; `cargo test --release -p ras-preprocess-cli --test cli all_stages_bald_eagle_bitwise` (`RAS_PREPROCESS_ALL_FIXTURE`).

#### Windows baseline at `93bf5bf`

The example catalogs list ten Bald Eagle geometry files. The table records strict
`ras-preprocess all --compare --out` results against the Windows native HDFs. The
counts cover datasets emitted by that command. The separate `structures` comparison
checks 2D bridge and weir connectivity on its available fixtures. The geometry
bundle preserves stored connection tables, and 2D bridge families of curves remain
unsupported. The [baseline evidence](../evidence/hec-examples-7.0x/baseline.json)
records native and Rust hashes, per-dataset results, and available structure checks.

| Geometry | Native 7.0.2 | Native 7.0.1 | Scope-guard reason |
|---|---|---|---|
| g01 | Bitwise, 21/21 | L2, 20/21 bitwise | — |
| g02 | Bitwise, 20/20 | L2, 19/20 bitwise | — |
| g03 | Bitwise, 20/20 | L2, 19/20 bitwise | — |
| g06 | Refused | Refused | river-reaches, cross-sections, bridges, inline-structures, lateral-structures, storage-areas, sa-connections |
| g08 | Refused | Refused | river-reaches, cross-sections, bridges, inline-structures, lateral-structures, storage-areas |
| g09 | Bitwise, 28/28 | L2, 27/28 bitwise | — |
| g10 | Refused | Refused | river-reaches, cross-sections, bridges, lateral-structures, storage-areas |
| g11 | Bitwise, 24/24 | Bitwise, 24/24 | — |
| g12 | Bitwise, 13/13 | Bitwise, 13/13 | — |
| g13 | Bitwise, 21/21 | L2, 20/21 bitwise | — |
| Chippewa_2D g01 | Bitwise, 14/14 | Pending native capture | — |
| Muncie g02 | Refused | Refused | river-reaches, cross-sections, lateral-structures |
| Muncie g04 | Refused | Refused | river-reaches, cross-sections, lateral-structures |

The Muncie rows above record the original baseline. The current 7.0.2
qualification is documented below.

The 7.0.1 L2 cases have one row-order mismatch in the Manning's n calibration
region `Internal Cells` table. Native and Rust contain the same cell IDs in each
spatial bin, with the same bin order. Sorting rows within bins gives a zero residual.
Rust follows the ordering that native 7.0.2 writes.
The g02 7.0.2 reference was generated through `RasProcess.compute_geometry` and
matches all 20 emitted datasets.

#### Mixed topology diagnostics

The comparison path in `xs-htab --compare` builds direct 1D/2D reach connections and
laterals to 2D flow areas. A 2D flow area has no water-level row in the 1D Skyline
matrix. A downstream mesh endpoint uses the reach's local discharge in the terminal
row, and native's packed `NSACON` reserves a slot for each direct mesh connection.
Native 7.0.1 fills the unused mesh slot with `0xCDCDCDCD` on Bald Eagle g08
and g10. The 7.0.2 references store zero. `xs-htab --compare` selects the fill
from the input's `File Version` and accepts both versions.

| Geometry | Selected topology datasets and attributes, plus storage polygon area where present | `XSEC Info` |
|---|---|---|
| Bald Eagle g06 | 48/48 bitwise | All three columns bitwise |
| Bald Eagle g08 | 49/49 bitwise | All three columns bitwise |
| Bald Eagle g10 | 49/49 bitwise | All three columns bitwise |
| Muncie g02 | 46/46 bitwise | All three columns bitwise |
| Muncie g04 | 46/46 bitwise | All three columns bitwise |

The [7.0.2 diagnostic evidence](../evidence/hec-examples-7.0x/mixed-topology-702.json)
records the native and Rust hashes.

Scope overrides allowed comparison of the 2D mesh kernels on all five geometries
with retained 7.0.1 and 7.0.2 references. The compared Stage 1 face profiles, Stage 2
cell roughness, Stage 3 face tables and Stage 4 volume-elevation tables matched in
both versions. On the Muncie g04 7.0.1 reference, the Manning's n region
`Internal Cells` table has a different within-bin row order. The 1,918 entries
have the same bin order and membership. All eight region datasets match
the 7.0.2 reference.

The 7.0.2 comparison reports show bitwise agreement for all 73 reported 1D
datasets and attributes on Bald Eagle g06 and all 74 on g08 and g10. These
counts include solver topology, cross-section properties, reach and junction
cell tables where present, flow distribution and storage polygon areas.
Both Muncie geometries match all 71 reported 1D datasets and attributes.

`ras-preprocess structures` regenerates the default river- and mesh-side
lateral station rows from authored inputs. It uses cut-line endpoints for
drawn weirs and the active headwater station chart for the mesh endpoints of
undrawn weirs. Both retained native versions match the complete
`Default Weir Connectivity` table on Muncie g02 and g04 (158 rows each) and on Bald Eagle g06, g08 and
g10 (181, 10 and 42 rows, respectively).

The 7.0.2 combined Muncie write-back matched 25 cross-section datasets,
40 solver-connectivity datasets, six group attributes, 12 mesh datasets and
158 weir-map rows in each geometry. Muncie g04 additionally matched all eight
land-cover region datasets. The production command ran without scope overrides.
Each written HDF was byte-identical to its retained native reference. The writer
stages the cross-section, mesh and weir
tables in one copy and verifies the retained solver connectivity and land-cover
region tables byte for byte before replacing it.

HEC-RAS 7.0.2 completed Muncie g02/p03 and g04/p04 through
`RasCmdr.compute_plan` on win-bench-a with `Run HTab=-1` and `UNET Use Existing IB Tables=-1`. The
input geometry products retained their bytes. The plan HDFs reproduced all 78
checked geometry datasets for g02 and all 86 for g04. Results matched across
257 datasets for p03 and 277 for p04. In each plan, the two compute-message
datasets and the compute-process metadata differed.

`ras-preprocess all` admits the qualified 7.0.2 layout when a completed native
geometry contains one reach, one mesh, cross sections, and weir-only laterals to the mesh. It verifies
the generated 1D and lateral data against that geometry and emits one bundle for
`scripts/hdf_writeback.py`. The 1D manifest records SHA-256 digests of the authored
hydraulic datasets when the bundle is computed. Write-back requires the target
and the live source to match that record. Regenerate bundles that lack it.

`all --compare --mixed-river-replay` compares 7.0.2 single-reach geometries
that contain both a 2D mesh and 1D bridges. It runs the mesh kernels
alongside the cross-section, inline auxiliary section, storage polygon
area, solver connectivity, and default weir mapping kernels. The comparison
uses the authored tables in the input HDF and its companion `.g##` where
needed for topology. The flag requires whole-geometry comparison and
refuses `--out`. The production bridge guard, the stage-only mixed river
guard, and the 7.0.1 scope remain in effect.

### 3.10 Muncie

| Case | Exercises | Result |
|---|---|---|
| muncie-g02 (p03) | 50 ft grid, 2 breaklines, one source plus a stitch TIN; base of most controlled cases | bitwise (J); 7.0.2 Mapper and fresh 7.0.2 PC HDF bitwise 28/28 against 7.0.1; bundle 12/12 |
| muncie-g04 (p04) | user Manning's n regions | bitwise (J). R2-1: all eight region datasets match both native 7.0.2 runs bitwise, including all 1,918 `Internal Cells` rows. In 7.0.1 the bins match in order and membership, with native variation in row order within each bin |

### 3.11 Weise

| Item | Record |
|---|---|
| Source | HEC-RAS example project Weise_2D, SI flume with walls; land cover, two overlapping calibration regions, polygon-only sediment bed material layer |
| Native | `weise-66` archive (6.6: stores no face profiles, so not comparable); `weise-701` archive (7.0.1 PC); 3 fresh Mapper runs (pythonnet, legacy sort) and 2 PC replays (a local work folder,plancompute-1..2}`); J `weise-g08` |
| Result | every producer reproduced bitwise with its own sort: the Mapper and PC paths differ in 32 face endpoints (max 4.9e-6 m) at equal-station ties. Stage 3 bitwise with either constant (Weise does not discriminate it). Sediment bed material classification bitwise (B) |
| Open | the root `Units System` says SI while some table attributes say ft ([oracles/README.md](../oracles/README.md)); unresolved |
| Reproduce | `cargo test --release -p ras-preprocess-stage4 --test stage1_parity` (fixtures `weise_701_archive`, `weise_701_mapper`, `weise_701_plancompute`); `scripts/weise_fresh_recompute.py`, `scripts/weise_plan_compute_replay.py` |

### 3.12 Ether Hollow

Retained 7.0.1 fixture from a debris-flow model (a local work folder, `RAS_PREPROCESS_ETHER_HOLLOW_G01`; copy in `fixtures-c\ether_hollow_701`). Steep terrain, one registered source. Stage 1 bitwise on 20,797 faces (legacy sort), Stage 3 bitwise, Stage 4 bitwise on 10,647 cells (2,298,186 values). Solver runs in

### 3.13 Chippewa_2D

HEC-RAS example project, authored 6.4, 433 cells and 814 faces, Composite LC and Multiple Face Mann n on, sediment layer of three overlapping polygons. The geometry references `..\Chippewa\…` files that do not exist.
- J found two Rust defects: a missing layer was silently treated as "no layer", and classification polygon priority was inverted (native: last stored polygon wins; 350 of 354 cells). Both fixed.
- P traced the layer lookup in 11 native runs (`scripts/endmc_p/chipvar.py`): the reference resolved against the geometry HDF's folder, else `External Dependencies\<file name>` beside it, else native writes no tables. The `.rasmap` is not used.
- Result: as shipped, cell n 433/433, sediment classes 354/354 and 814/814, all bitwise.
- Reproduce: `cargo test --release -p ras-preprocess-terrain --test chippewa_701` (`RAS_PREPROCESS_CHIPPEWA_701`, default a local work folder): `sediment_polygon_priority_is_last_wins`, `stale_reference_resolves_through_external_dependencies`, `missing_land_cover_layer_is_an_error`.

### 3.14 Davis

DavisStormSystem g02 (p02), authored 6.7b5: 2 areas (2,941 + 36 = 2,977 cells, 5,590 faces), pipe network. Bitwise at every stage (J).

### 3.15 Retained stock Windows 7.0.2 geometry comparisons

The [replay record](../evidence/hec-examples-7.0x/archived-plan-geometry-702.json)
covers 47 cataloged geometry files for which an earlier RAS Commander
native plan preprocess wrote a 7.0.2 geometry HDF. Each replay verified the native
receipt and geometry HDF hashes, the original geometry file's CRC against the
6.6 or 7.0 example archive, and the change from the delivered geometry HDF when
one was present. Each row identifies its retained native case. The Rust command
ran on a local copy and compared every emitted dataset.

| Result | Geometries |
|---|---:|
| Every emitted dataset bitwise | 14 |
| Production scope-guard refusal | 31 |
| Emitted datasets differ | 2 |

Weise `Weise.g08` and Muncie `Muncie.g01` matched 22/22 and 67/67 emitted
datasets, respectively. UngagedAreaInflows `Ungaged_area.g02` matched 12/51.
Its native witness has 93 cross-section property rows for 91 authored cross
sections, and plan p02 specifies two ungaged-area lateral inflows. Simplified
Physical Breaching `L40_Levee_Outflow_H.g02` matched 62/67. Its `XSEC Value`
L2 norm is 0.055857 in the stored mixed-column values. Four Skyline datasets
differ, including a five-element native `ICSP` and a four-element Rust `ICSP`.

## 4. Controlled cases by workstream

### 4.1 Workstream B: Stage 2 fixtures

Oracle production drives, archived copies and local reruns are recorded in the producer-location audit.

Bald Eagle g09 (`BaldEagleCr`, 18,066 real and 1,531 virtual cells), authored by `scripts/stage2_fixtures.py`; each variant at `be701-<variant>\{prep,run1,run2}` under a local work folder, `fixtures-i` or `fixtures-d` (`RAS_PREPROCESS_STAGE2_FIXTURES`). Native 7.0.1 Mapper, 2 byte-identical runs each. Manifests `oracles/bald-eagle-701-<variant>-mapper.json`.

| Variant | Flags and layers | Native default | `--correct-composite-mask` against its native reference |
|---|---|---|---|
| `base` | SCS infiltration, percent impervious, one region, `Main Channel` classification polygon | bitwise 20/20 | 20/20 (nothing to correct) |
| `clc` | + Composite LC | bitwise 20/20 | 13/20; D-4 changes 2,184 of 18,066 real cells' n |
| `mfn` | + Multiple Face Mann n | bitwise 20/20 | 20/20, including with the D-5 share approximation |
| `both-local-701`, `both-local-702` | MFN + CLC, 21-row calibration input | 20/20 against each local-disk native | 13/20 (D-4) |
| `both` (historical) | MFN + CLC, produced on H: with 21 calibration rows | 17/20 against H: | 20/20 against H: with `--hecras-network-share-mfn-drop` alone |
| `dc` | Deficit & Constant infiltration | bitwise 20/20 | 20/20 |
| `ga-full` | Green-Ampt, optional parameters filled | bitwise 23/23 | 23/23 (no Composite LC). Run 2026-11-29 (X) |
| `ga-full-clc` | Green-Ampt + CLC | bitwise 23/23 | 13/23; D-4 |

The plain `ga` variant (starter Green-Ampt layer) fails natively (D-2) and has no runs. Weise 7.0.1 serves as the sediment fixture in the same test. Reproduce: `cargo test --release -p ras-preprocess-terrain --test stage2_parity` (writes `evidence/stage2-parity/<variant>.json`; `RAS_PREPROCESS_STAGE2_VARIANTS`, `RAS_PREPROCESS_STAGE2_REPORT`); `cargo test --release -p ras-preprocess-cli --test stage2_corrections`; `scripts/native_default_x/compare.py`; `scripts/d4_partition/`.

### 4.2 Workstream J: Composite LC and Multiple Face Mann n variants

| Case | Content | Result |
|---|---|---|
| be-g01-clcmfn | g01 (89,879 cells, 87,039 real) with Composite LC and MFN on | bitwise 12/12 against the J oracle and against native reruns at worker limits 1, 2, 4, 8, 1, 8 (2026-11-29), with the one-mask D-4 rule. The former 4,000-cell rule (J to X) differed at cells 68,000 and 68,001, up to 0.0039 (`evidence/d4-partition/`) |
| be-g09-clcmfn | g09 with CLC and MFN on | bitwise, all Stage 2 families |

### 4.3 Workstream K: terrain modifications

Native 7.0.1 Mapper oracles of cases written with `RasTerrainModWriter` on Muncie g02 (and `muncie-t0`, face profile filter tolerance 0) and Bald Eagle g09. Specs and fits: `evidence/terrain-mods/`; per-case records in `evidence/terrain-mods-l/cases.json`.

| Cases | Forms | First result (K) | Current |
|---|---|---|---|
| p1, p2, p1t, p2t, p5t, p6t, p7t | constant polygons crossing faces (rotated square, rectangles, 45° diamond, slope-2 parallelogram): the 87 measured crossings | Stage 4 only, bitwise 5,765/5,765; Stage 1 refused | bitwise at every stage (L) |
| c0t–c4t | straight channels: profile-less, clamped, scaled, sloped 487 ft with 100 ft splits | Stage 4 bitwise (c0t refused) | bitwise (L) |
| i_chan, i_levee, j_bend_flat, j_bend_full, j_bend_sym | bent ground lines | refused (joint not reproduced) | bitwise (L) |
| i_ell, i_multi2, be_multi | 3 ellipses; 10 overlapping layers; 7 layers on Bald Eagle with one polygon in stitch-TIN cell 15216 | bitwise 12/12 (Muncie), 20/20 (Bald Eagle) | bitwise |
| i_poly_set, i_poly_hi, i_poly_lo, j_straight_clamp, j_straight_full, i_levee2, i_levee3 | single polygons (SetValue, SetIfHigher, SetIfLower), straight channels and levees inside cells | bitwise 12/12 | not in the 41-case regression set; last checked at the K binary |

Reproduce: `cargo test --release -p ras-preprocess-cli --test terrain_mods` tests `supported_modifications_muncie_bitwise`, `supported_modifications_bald_eagle_bitwise`, `polygon_crossing_faces_bitwise`, `bent_ground_line_bitwise` (`RAS_PREPROCESS_TERRAIN_MODS_FIXTURES`, default a local work folder); refusal and reader tests in `crates/ras-preprocess-stage4/tests/terrain_modifications.rs`.

### 4.4 Workstream L: modifications crossing faces

Native 7.0.1 Mapper oracles on Muncie g02 (`scripts/terrain_mods_l/`). Each case comes at the default 0.01 tolerance and at tolerance 0 (`*t`).

| Cases | Content | 7.0.1 result | Current |
|---|---|---|---|
| l1b, l1bt | 26 features, one per 500 ft block: concave, triangle and pentagon polygons in SetValue, SetIfHigher, SetIfLower, Add; interior and perimeter control points; boundary elevations stored and sampled; circle, ellipse and Add circle; bent, curvy, profile-less and Max Reach < Top Width channels; levees; a SetValue channel; a control-point levee; an Add levee; a joined system; overlapping layers | bitwise | follows 7.0.2 (V-1): bitwise 12/12 against 7.0.2; against 7.0.1 differs on 22 Stage 1 faces (l1bt) |
| l2, l2t, l3t | ground-line systems mixing unnamed, lone-named and joined features in four layers | bitwise | bitwise against 7.0.2; l3t differs from 7.0.1 on 206 faces (V-1) |
| l1, l1t | as l1b with 2 rotated non-circular ellipses (30° and -63.5°) | refused (rotated ellipse) | bitwise 12/12 against 7.0.2 (W) |
| t_elc, t_safb, t_ve, t_upgu | real layers transplanted onto Muncie, densest 6,000 × 3,200 ft window, tolerance 0.01 | bitwise | bitwise |
| t_{elc,safb,ve,upgu}_r{0,1,2}t | 3 windows per model, tolerance 0 (12 cases) | bitwise except `t_safb_r1t` face 6158 (1 ulp in one crossing station) | bitwise since N |

L also isolated two harness pitfalls (cases x1–x7): native silently ignores polygon and polyline layers stored contiguously, and a recompute in the same process that just wrote the terrain with h5py once ignored every modification.

Reproduce: `terrain_mods` tests `l_every_form_crossing_faces_bitwise` (l1bt, 7.0.2 oracle, 1 and 8 threads), `l_ground_line_systems_bitwise` (l3t), `l_polygon_buffer_bitwise` (p7t), `l_transplanted_real_layers_bitwise` (`t_safb_r0t`, `t_upgu_r0t`, `t_ve_r0t`, `t_elc`), `v_differs_from_native_701_by_the_defect_faces` (`RAS_PREPROCESS_TERRAIN_MODS_L_FIXTURES`, default a local work folder; `RAS_PREPROCESS_TERRAIN_MODS_V_FIXTURES`, default `fixtures-v`). Full set: `scripts/residuals_m/regress.py`.

### 4.5 Workstream O: spatial-index order

Polygon layers of 48 or more polygons whose boxes overlap, laid out so that ID order and bin order disagree. Native 7.0.1 Mapper, 2 runs each, byte-identical. `evidence/overlap-o/cases.json`.

| Case | Base | Polygons | Bins | Result |
|---|---|---:|---|---|
| `o_c2`, `o_c2t` | Muncie | 64 | 1 × 2 | bitwise 9/9, both runs |
| `o_r2t` | Muncie t0 | 96 | 2 × 1 | bitwise |
| `o_c3t` | Muncie t0 | 96 | 1 × 3 | bitwise |
| `o_g4t` | Muncie t0 | 160 | 2 × 2 | 1 face (32) 1 ulp until R (O-1); bitwise since R |
| `o_g4t2` | Muncie t0 | 160 | 2 × 2 | bitwise |
| `o_be_c2`, `o_be_r2` | Bald Eagle g09 | 64, 96 | 1 × 2, 2 × 1 | bitwise |

All 8 are bitwise against 7.0.2 as well (U). Reproduce: `terrain_mods` test `o_indexed_overlapping_polygons_bitwise` (`o_c2t` at 1 and 8 threads, `o_r2t`, `o_g4t2`; `RAS_PREPROCESS_TERRAIN_MODS_O_FIXTURES`, default `fixtures-o`); `scripts/overlap_o/`.

### 4.6 Workstreams P, R, S: levee control points

Muncie t0 cases from `scripts/endmc_p/gen_cpend.py`, `gen_qprobe.py` and `scripts/stage2_r/`, native 7.0.1 Mapper.

| Case | Content | Result |
|---|---|---|
| `p_cpend_t` | 11 features: synthetic starts with 5 control points beyond a levee start, the ELC junction transplant (control points 401–405), 8 end cases | bitwise since R (quadtree query order) |
| `q_0_after` | 10 control points | bitwise since R |
| `q_200_after`, `q_200_before` | 210 control points | bitwise |
| `qt_1000` | 1,000 fillers within ±200 ft (leaves split) | bitwise |
| `qw_1015`, `qw_1100` | 1,015 / 1,100 fillers within ±1,500 ft | bitwise |
| `q_1100_after` | 2 levees, 1,110 control points | native nondeterministic (S, `evidence/faces-s/r4-levee-drop-native.json`): 3 rebuilds, 2 apply both levees (51 faces, identical hashes) and 1 applies none; Rust bitwise with the 2 that apply them. Single-levee variants (`f1only`, `f2only`) and 210-point variants (`f1only_c200`, `both_c200`) bitwise |

### 4.7 Workstream T: region scope and coarse land cover

| Case | Content | Native | Result |
|---|---|---|---|
| S-2 two-area region | Bald Eagle g11, one Manning's n region `Span Both n` covering parts of both areas (`GeomLandCover`), every class at 3× | PC (`run_geometry_preprocessor("18", geometry_only=True)`) and Mapper | bitwise against both (before T: 33 cells and 57 face tables in `Upper 2D Area`) |
| S-1 g09 lc120 | be-g09-clcmfn with its land cover resampled to 120 ft | Mapper | all compared datasets are bitwise with the D-8 default. [R2b comparison](../evidence/residuals-r2b/fullcmp-lc120-r2b.json) |

Scripts `scripts/closure_t/s2_case.py`, `s1_case.py`; native cases in a local work folder,s1}\proj` (scratch, not committed).

### 4.8 Workstream W: rotated ellipses

Muncie g02 cases from `scripts/ellipse_w/gen_specs.py`, written with `mkcase.py` under `MKCASE_HECRAS_VERSION=7.0.2`; native 7.0.2 Mapper, 2 runs each identical in all 28 area datasets. Fixtures a local work folder (`RAS_PREPROCESS_TERRAIN_MODS_ELLIPSE_FIXTURES`). Records `scripts/ellipse_w/evidence/`.

| Case | Rotated non-circular ellipses | Default against 7.0.2 | Faces the correction changes | Corrected against native: max station / elevation difference |
|---|---|---|---:|---|
| w_rot | 10: 30, 45, 90, -63.5, 150, 0.01, 0.033 (snap), 180, 270, 7.3°; radii ratio 2–4; SetValue, SetIfHigher, SetIfLower, Add | bitwise 12/12 | 161 | 4.30 ft / 1.53 ft |
| w_edge | 8: near-tangent miss and shallow graze (1e-3 ft), centre on a face midpoint and on a face point, 250 × 25 sliver, 12 × 5 inside one cell, 405 and -300° | bitwise 12/12 | 118 | 4.30 ft / 3.04 ft |
| w_multi | 3 large ellipses in two overlapping layers, plus a rotated circle and an unrotated ellipse | bitwise 12/12 | 120 | 47.4 ft / 0.072 ft |
| l1, l1t | 2 | bitwise 12/12 | 37 (36 profiles) / 37 | 45.3 ft / 1.60 ft; l1t count mismatches only |

The first run differed only on w_rot face 848, which lies outside its ellipse's own box but inside the rotated-rectangle box native tests; the Stage 1 pre-filter was widened and the case became bitwise. Reproduce: `terrain_mods` tests `w_rotated_ellipses_native_bitwise`, `w_correction_flag_changes_and_records`, `w_correction_flag_without_rotated_ellipses_is_native`, `w_correction_recorded_in_manifest_and_hdf`; `scripts/ellipse_w/verify.py ellipse`.

### 4.9 Regression sweeps

| Sweep | Binary | Set | Result |
|---|---|---|---|
| T (last full sweep) | `t1` (2026-11-28) | 41 K/L cases; 19 J cases; 22 Stage 2 family oracles; 8 O × 2 runs; Scott AFB; Upper Guadalupe 3; ELC; Vermilion; S-1, S-2 | 41/41; J 18/19 (be-g01-clcmfn 2 D-4 cells); families 22/22 but the same 2 cells; O 8/8 both runs; Scott AFB and Upper Guadalupe 3 bitwise; ELC face 49594; Vermilion 6 L-1 faces, 5 centroids, cell 68803 (`evidence/closure-t/`) |
| W regression | `45a5804` | l1b, l1bt, l2, l2t, l3t; Scott AFB, Upper Guadalupe 3, ELC, Cummins 10 m, Muncie g02, Bald Eagle g09, against staged 7.0.2 files | bitwise except ELC face 49594; bundle hashes unchanged since V |
| X regression | `45a5804` vs `511fcb9` | 12 cases: 6 Stage 2 fixtures and 6 real models | byte-identical bundles, native and corrected, in every row (`scripts/native_default_x/evidence/`, 12 files) |
| X regression rerun | `45a5804` vs the one-mask D-4 build (2026-11-29) | 13 cases: the 12 plus `be701-ga-full`; each correction also alone | byte-identical bundles, native and corrected, in every row; `ga-full` 23/23 in every run (`evidence/d4-partition/x-regression/`, 13 files) |
| `cargo test --workspace --release` | `511fcb9` | 171 tests | 171 passed, 0 failed, 1 ignored (`deferred_minima_microbenchmark`) |
| `cargo test --workspace --release` | one-mask D-4 build (2026-11-29) | 172 tests | 172 passed, 0 failed, 1 ignored (`deferred_minima_microbenchmark`) |
| `cargo test --workspace --release --no-fail-fast`, `RAS_PREPROCESS_REQUIRE_FIXTURES=1` | integration branch `feat/integration-1d-pipes` (2D + D1 `fcce72a` + P1 `ee8d132`), 2026-12-01 | 244 tests in 35 test binaries | 243 passed, 0 failed, 1 ignored (`deferred_minima_microbenchmark`), 0 `FIXTURE_SKIP`/`FIXTURE_MISSING` (227 of 228 on D1 `3acdcea`) |
| R2 regression (`regress.py --j --upgu`, `RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS=all`) | `r2a` (T-2 fix, 2026-12-01) | K/L 41 (of which 20 K, 21 L), J 19, Scott AFB, Upper Guadalupe 3 Stage 1 | 55 bitwise; l1b, l1bt, l2, l2t, l3t differ from their 7.0.1 oracles by the V-1 faces only; Scott AFB and Upper Guadalupe 3 bitwise; ELC and Vermilion full pipelines as (`evidence/residuals-r2/`) |
| `cargo test --workspace --release`, `RAS_PREPROCESS_REQUIRE_FIXTURES=1` | R2 (2026-12-01) | 195 tests | 194 passed, 0 failed, 1 ignored (`deferred_minima_microbenchmark`); no fixture skipped |
| `cargo test --workspace --release --no-fail-fast`, `RAS_PREPROCESS_REQUIRE_FIXTURES=1` | integration branch `feat/integration-1d-pipes` (2D + D1 `b73abef` + S2 `8d8733f` + P1 `6e279d1` + R2 `c14559b` + S1 `6f70ae5`), 2026-12-01 | 305 tests in 40 test binaries (33 test targets, 7 doc-test runs) | 304 passed, 0 failed, 1 ignored (`deferred_minima_microbenchmark`), 0 `FIXTURE_SKIP`/`FIXTURE_MISSING` |

The 2026-11-29 gap sweep retained its native 7.0.1 and 7.0.2 HDFs and run receipts, along with comparison reports, at a local work folder.

### 4.10 Solver handoff (workstreams A and F, and modified terrain)

Rust tables were written into staged `.g##.hdf` copies with the guarded writer and solved with HEC-RAS 7.0.1 (and 7.0.2 for SV-04) via `RasCmdr.compute_plan(..., force_rerun=True)`. Every run reported "Mesh property tables are current".

| ID | Case | Tables written | Result |
|---|---|---|---|
| SV-01 | Ether Hollow p01 | Rust Stage 3 (A), then Rust Stage 2–4 (F) | cell WSE, depth and face velocity, series and maxima, bitwise equal to native; compute messages equal. Canaries (n × 1.25; cell volume × 1.05) change results (max 0.70 ft, 0.59 ft), so the solver reads the written tables |
| SV-02 | Bald Eagle p03 (g09) | as SV-01 | bitwise equal; canaries change WSE by up to 3.55 ft (n) and 1.15 ft (volume) |
| SV-03 | Bald Eagle p03, `clc` geometry, D-4 corrected vs native | corrected Stage 2 | no rain: bitwise. 2.0 in at 1 in/hr: infiltration −1.04 acre-ft (−0.037%); maximum WSE differs in 8,830 cells, max +1.24 / −0.69 ft; time series up to 3.29 ft at cell 17721 |
| SV-04 | Scott AFB (`SAFB_RAS2D` p07 / g01, 13 terrain-modification layers, 6,592 obstructed faces; 30-min window with 0.5 h IC ramp-up) | Rust Stage 1–4 (12 datasets) on fresh local-disk HEC-RAS 7.0.1 and 7.0.2 native geometries | both 7.0.1 and 7.0.2 report `"Scott_AFB_2D: Mesh property tables are current."` with no geometry recompute; all 10 unsteady output arrays (`Water Surface`, `Face Velocity`, `Depth`, maxima, minima) and all 7 `Volume Accounting` attributes are bitwise identical to native (2,558 wet cells, max depth 5.90 ft), with 0 untouched datasets changed (only known N-3 stitch-TIN cell `7808` differed in `Cells Volume Elevation Values` prior to solve). Cell-volume × 1.25 canaries also report current tables and diverge cleanly on both 7.0.1 and 7.0.2 (WSE max Δ 3.11 ft, face velocity max Δ 3.41 ft/s, wet cells 2,558 → 2,324), proving the solver consumes the Rust-written modified-terrain tables |

Because the native tables are byte-identical to native, SV-01 and SV-02 prove that the solver accepts the Rust tables, not that it accepts tables that differ from native. SV-04 extends solver-handoff proof to real modified terrain across both HEC-RAS 7.0.1 and 7.0.2. Evidence: `evidence/solver-handoff-*.json`, `evidence/solver-full-rust-701.json`, `evidence/solver-d4-composite-impact-701.json`, `evidence/solver-terrain-mods-safb-701-702.json`. Scripts: `scripts/solver_handoff.py`, `scripts/solver_full_rust.py`, `scripts/hdf_writeback.py`.

#### Public CI terrain-modifications fixture (`Chippewa_2D`)

To eliminate CI skipping for terrain-modification face-crossing coverage, `tests/fixtures/chippewa_terrain_mods/` commits a compact public fixture derived from the HEC-RAS 7.0 `Chippewa_2D` example (433 cells, 814 faces, pure 2D, no scope overrides) with twelve face-crossing modification layers authored via `RasTerrainModWriter` and RAS Mapper's chunked/gzip `/Modifications` layout: `Channel_FaceCross` (`Levee`/`Channel`, `SetIfLower`), `Fill_GroundLine` (`Levee`/`Levee`, `SetValue`), `Levee_FaceCross` (`Levee`/`Levee`, `SetIfHigher`, bent sloped polyline), `Pond_ControlPts` (`Polygon`, `boundary_from_terrain` + 3 `Control Points`), `Polygons_Const` (`Polygon`, `SetValue`/`SetIfLower`/`Add`), `Ellipses_FaceCross` (`Circle`, circle + axis-aligned ellipse + rotated non-circular ellipse exercising W-1 on 7 faces + overlapping `Add` circle), `Polygons_ShapeZ` (`Polygon`, 3-col `[X, Y, Z]` `Use ShapeFile Z Elevations = 1` + interior `Control Points`), `Polygons_MultiPart` (`Polygon`, 2 disjoint islands + outer-with-hole), `Rectangles_FaceCross` (`Rectangle`, unrotated + rotated, all 4 merge modes), `Triangles_FaceCross` (`Triangle`, unrotated + rotated, all 4 merge modes), `Piers_FaceCross` (`Pier`, 135° dual-ellipse-cap + dual-triangle + mixed + cap-only), and `Trees_FaceCross` (`Tree`, rotated `Rectangular` + `Sharp` trunks with root wads across `SetValue`/`SetIfHigher`/`Add`). Native HEC-RAS 7.0.1 and 7.0.2 preprocessors produced 28/28 bitwise-identical 2D datasets on local disk (241 obstructed faces, 155 faces with changed minimum elevation, 171 cells with changed minimum elevation), and the engine matches both releases bitwise across Stages 1–4 (`814/814` faces, `461/461` face points, `433/433` cells, `12,706/12,706` cell volume-elevation values). The committed native 7.0.2 oracle runs unconditionally in CI (`ci_public_chippewa_terrain_mods_bitwise`, `ci_public_chippewa_w1_correction_opt_in_and_markers`), alongside fail-closed unit tests covering the mixed stacks containing Phase 3 terrain modifications and refused polygon sub-forms (`phase3_layers_in_a_mixed_stack_are_refused`, `unsupported_polygon_phase2_subforms_are_refused`). Reproducer: `scripts/build_chippewa_terrain_mods_fixture.py`.

#### Terrain-modifications Phase 2 native oracle matrix (`Chippewa_2D`, 7.0.1 and 7.0.2)

Nine isolated `Chippewa_2D` oracle cases were preprocessed on local disk under both HEC-RAS 7.0.1 and 7.0.2 (`RasCmdr.compute_plan`, single-worker managed thread pool, `clear_geompre=True`, `force_geompre=True`). All 9 cases produced 28/28 bitwise-identical 2D datasets between 7.0.1 and 7.0.2, and the engine matched both releases bitwise across every 2D stage (`814/814` faces, `461/461` face points, `433/433` cells):

| Case | Modification forms exercised | Obstructed faces | 7.0.1 vs 7.0.2 | Engine vs 7.0.1 & 7.0.2 |
|---|---|---:|---|---|
| `poly_shapez` | 3-col `[X,Y,Z]` `Use ShapeFile Z = 1` (`SetIfHigher` + interior CP, `SetIfLower`, `Add`, `NaN` skip) | 44 | 28/28 bitwise | bitwise (Stages 1–4) |
| `poly_shapez_4col` | 4-col `[X,Y,Z,M]`, finite `Elevation Value` `SetValue`, `GenB=1` + `ShapeZ=1` precedence | 23 | 28/28 bitwise | bitwise (Stages 1–4) |
| `poly_mp_islands` | Multi-part polygon (2 disjoint islands, `SetValue`, native TIN bridging & buffer strip) | 15 | 28/28 bitwise | bitwise (Stages 1–4) |
| `poly_mp_hole` | Multi-part polygon (outer ring + interior hole, `SetIfHigher`, native hole-fill TIN) | 68 | 28/28 bitwise | bitwise (Stages 1–4) |
| `rectangles` | `Rectangle` (0°, 27.5°, −41°, 90°, overlapping, all 4 merge modes, `NaN` skip) | 26 | 28/28 bitwise | bitwise (Stages 1–4) |
| `triangles` | `Triangle` (0°, 33°, −52°, 17.5°, general + isosceles, all 4 merge modes, `NaN` skip) | 36 | 28/28 bitwise | bitwise (Stages 1–4) |
| `piers` | `Pier` (unrot/rot dual-ellipse, dual-triangle, mixed E+T/T+E, body-only, cap-only, `NaN` skip) | 31 | 28/28 bitwise | bitwise (Stages 1–4) |
| `trees` | `Tree` (`Rectangular` & `Sharp` trunks, rotated, `SetValue`/`SetIfHigher`/`SetIfLower`/`Add`, `Add` with `NaN`, multi-face `RootWad`) | 23 | 28/28 bitwise | bitwise (Stages 1–4) |
| `affine_stress` | `f32` datasets for all 4 affine types, whole-face containment, cap-only dual-triangle pier, `48°` dual-ellipse pier, `Tree` with `RootWadThickness > RootWadDiameter` | 83 | 28/28 bitwise | bitwise (Stages 1–4) |

### 4.11 D1 cross-section hydraulic property tables

D1 computes every 1D cross-section dataset (`Property Tables`, `Flow
Distribution`, `XSEC Properties`) of HEC-RAS 7.0.2 geometries. Each geometry
and plan HDF pair gives the same comparison counts. With the round-6 rules
(closed lids, pilot channels, outer crossings, the station-0 slice cut,
`Z_OB_Store` on the levee profile), every computed element of every D1 and S2
fixture is bitwise, with no pinned difference. Partial lids, soffits that
touch the ground inside the section and Manning's n Calibration's six
obstruction layouts stay refused. Dataset counts are in the
D1 status record.

The guarded Rust writer was checked on the public **Lateral Structure Overflow Weir**
example (`LatMultXS.g01.hdf`, unsteady plan `01`) using HEC-RAS 7.0.2 through
RAS Commander on win-ref-a. The staged copy had one changed value and one extra
row in `Cell Value`. The writer restored the native 1,282 rows, verified 26
written datasets and four native alias paths, and matched the digests of all
75 untouched dataset paths. The backup matched the staged input byte for byte.
Both solver runs completed with geometry preprocessing disabled. The plan HDFs
matched the 70 tracked geometry datasets, and 156 result datasets were bitwise
identical. The compute messages and process summaries recorded each run's own
paths, timestamps and durations.

| Fixture | Sections computed | Whole-geometry tables | Write-back vs. native | HEC-RAS 7.0.2 plan from written files |
|---|---:|---|---|---|
| Bridge Hydraulics (Beaver Creek) | 57/57 | computed, all 25 datasets bitwise | identical (g01, p03) | unsteady p03 succeeds, results identical |
| Bald Eagle Creek, XS variant | 178/178 | computed, all 25 datasets bitwise | identical (g01, p01) | unsteady p01 succeeds, results identical |
| Junction Hydraulics | 20/20 | computed, all 27 datasets bitwise | identical (g01, p01) | unsteady p01 succeeds, results identical |
| Beaver Creek obstruction | 57/57 | computed, all 25 datasets bitwise | identical (g01, p03) | unsteady p03 succeeds, results identical |
| West Fork Calcasieu | 1,808/1,808 | computed, all 27 datasets bitwise | identical (structure-free variant g01) | structure-free variant: unsteady p01 (inline boundaries, 1 day) succeeds, results identical |
| Round-3 constructed (Junction Hydraulics g03) | 14/14 | computed, all 27 datasets bitwise | identical (g03), including the 120 × 14-row slice chunks | not run (geometry-only fixture) |
| Round-4 constructed (Junction Hydraulics g03) | 14/14 | computed, all 27 datasets bitwise | identical (g03), including the 120 × 14-row slice chunks | not run (geometry-only fixture) |
| Round-5 constructed, `proj5` and `proj5c` | 14/14 each | computed, all 27 datasets bitwise | not written | not run (geometry-only fixture) |
| Overflow g01, g02 (S2; 1 inline weir) | 11/11 + 1 auxiliary | computed, all 25 datasets bitwise | [inline qualification](#inline-weirs-and-gated-spillways) | not run |
| Inline_3Gates, RulePoolAndLat, RuleTimeofDay (S2; gated inline weir) | 35/35 + 1 auxiliary | computed, all 25 datasets bitwise | [inline qualification](#inline-weirs-and-gated-spillways) | not run |
| RuleAndTimeSeries g01 (S2; inline weir, storage areas) | 35/35 + 1 auxiliary | computed, every 1D table bitwise | [inline qualification](#inline-weirs-and-gated-spillways) | not run |
| Dam Breaching g03 (S2; inline weir, storage areas, bridges) | 107/107 + 1 auxiliary | computed, every ordinary 1D table bitwise | `all` refuses the bridge families | — |
| HagerLatWeir g02 (S2; banks on end walls) | 21/21 | computed, all 25 datasets bitwise | written by `all` (the S2 end-wall refusal was lifted at integration) | not run |
| Round-6 constructed `zmn6` (Junction Hydraulics g03) | 14/14 | computed, all 27 datasets bitwise | not written | not run (geometry-only fixture) |
| Round-6 constructed `lid6` (Junction Hydraulics g03) | 11/14 | two closed lids bitwise (with and without the slot); two partial lids and a soffit touching the ground refused | — | — |
| Orleans g04 (S2; 284 lidded sections, storage areas) | 335/335 + 1 auxiliary | every element bitwise, including 21,025 lidded slices and 5 junctions; storage areas computed since the S2 merge | — | — |
| Canal g01 (S2; 66 pilot sections, 2 inline weirs) | 775/775 + 2 auxiliary | computed, every dataset bitwise | not written | not run |
| Manning's n Calibration g01 (S2; 2 inline weirs, obstructions) | 388/394 + 2 auxiliary | obstruction layouts refused; every computed element bitwise | — | — |

West Fork's archived boundary data (`Delta_2020_HMS_Results.dss`) is not
retained, so its plan cannot run as authored. The HEC-RAS check gives the
native and engine copies of the structure-free variant identical constant
inline hydrographs and a one-day window (`scripts/xs_tables/runnable_copy.py`).

The writer caps each slice-dataset chunk at min(floor(50,000 / W), 120 x
sections) rows, as 7.0.2's compression helper does (`3acdcea`). Bridge
Hydraulics, Beaver Creek obstruction, Junction Hydraulics and West Fork stay
refused in production because of their structures; the rows above allow them
for validation.

The three constructed fixtures were built to settle
single native rules (vertical faces on banks and cuts, end-point and face
levees, abutting, unsorted and blank-crest blocks, an inactive last interval,
interior run starts on a face, a zero-width right overbank and a blank crest
under an honoured HTAB request). Each holds one native geometry-only run;
round 5 holds two (`proj5`, `proj5c`). The S2 fixtures are the S2
workstream's frozen native geometries (`RAS_PREPROCESS_S2_FIXTURES`).

The fixture root defaults to a local work folder and is
configurable through `RAS_PREPROCESS_XS_FIXTURES`. `native_grid` asserts every
elevation, packed offset and row count. `native_bitwise` asserts every
computed value and pins the refusal counts. `native_tables` asserts the
whole-geometry output, its inventory and shapes. The scope check admits river reaches, cross sections and junctions in 1D-only
7.0.2 geometries. Bridges, culverts and multiple openings require native preprocessing.

#### Inline weirs and gated spillways

The inline crest and upstream ground form an auxiliary cross section. The
preprocessor writes its HTAB after the ordinary cross-section HTABs and splits
the bounding reach cell into two cells with half the upstream reach lengths
each. Flow-distribution and cross-section properties retain one record per
ordinary cross section. The 1D connectivity includes an inline structure node.
The native HDF has an empty `Geometry/Structures/Property Tables` group with
`NRCF = 0` on the qualified examples. The unsteady solver evaluates gate
hydraulics from the authored configuration at runtime. [HEC-RAS Geometric Preprocessor](https://www.hec.usace.army.mil/confluence/rasdocs/rasum/latest/performing-a-1d-unsteady-flow-analysis/performing-unsteady-flow-calculations/geometric-preprocessor)

`all --out` and `xs-htab --out` build the 1D bundle for US Customary, 1D-only
HEC-RAS 7.0.2 inline weirs, gated spillways, and inline culvert groups with no
separate structure rating family (`Use RC Family = 0`, `HTAB RC Count = 0`, and
an empty `Geometry/Structures/Property Tables` group).
HTAB overrides, rating families and mixed 1D/2D layouts
require native preprocessing. The refusal also applies when the engine
cannot construct an auxiliary section from the crest and the adjacent
bounding sections. HEC-RAS 6.6 and 6.4.1 require their native preprocessors.

The retained 7.0.2 native fixtures were each preprocessed twice through
RAS Commander. Both native runs produced identical dataset values per
fixture. Compare the 1D products with
`xs-htab GEOMETRY.g##.hdf --compare --power-body l9`.
The dataset counts include cross-section and reach-cell tables,
flow-distribution data, solver connectivity, and storage-area polygon areas
where present. The native examples each include gate groups. The fixture-free
tests exercise admission with both zero and multiple gate groups.

| HEC example geometry | Cross sections | Inline structures | Bitwise datasets |
|---|---:|---:|---:|
| `Inline_3Gates.g01` | 35 | 1 | 64 |
| `Overflow.g01` | 11 | 1 | 64 |
| `Overflow.g02` | 11 | 1 | 64 |
| `RuleTimeOfDay.g01` | 35 | 1 | 64 |
| `RulePoolAndLat.g01` | 35 | 1 | 64 |
| `RuleAndTimeSeries.g01` | 35 | 1 | 67 |
| `InlineStructureE.g01` | 57 | 1 | 66 |
| `StPaul.g02` | 60 | 1 | 64 |
| `ROCK_TEST.g02` | 180 | 2 | 64 |
| `Manning'snCalibra.g01` | 384 | 2 | 105 |

For each geometry, the write-back check removed the generated tables from a
copy of the native HDF, rebuilt the bundle with `all --out`, and applied
`scripts/xs_tables/write_back.py`. The regenerated datasets match native
values, HDF5 datatypes, chunk layouts and attributes. The check also compares
six solver connectivity group attributes per geometry and verifies the
empty structure rating-family group.

The retained S2 cases are exercised by the `storage_s2` integration tests
when `RAS_PREPROCESS_S2_FIXTURES` is set. The normal PR checks run without
these native fixtures.

### 4.12 Workstream R2: D-4 workers, regions, D-2

Status note. Native runs through RAS Commander on a CLB host (8 logical CPUs), on D:.

| Case | Native | Result |
|---|---|---|
| D-4 `clc` at worker limits 4, 5, 6, 7, 8, 12, 16 | 7.0.2 Mapper (`native_workers.py`); 5–8 byte-identical to 7.0.1, 16 the same 72 cells | the engine rule (.NET `Parallel.For` schedule) is bitwise with all 7 runs in every Composite LC dataset; the one-mask rule differs at 5–16 |
| D-4 g01 Composite LC + MFN at 4, 5, 8, 12, 16 | 7.0.2 Mapper | bitwise with all 5 (g01 does not discriminate) |
| `be-g02-clc` (new: g02 with Composite LC, 28,449 real cells) at 1, 4, 5, 8, 8, 10, 12, 16 | 7.0.1 conversion (`prep_clc_case.py`), 7.0.2 Mapper | bitwise with all 8 (g02 does not discriminate) |
| Muncie g04 roughness regions | 7.0.2 plan-compute preprocess of `RasExamples` Muncie, 2 identical runs | All eight `Geometry/Land Cover (Manning's n)` datasets match bitwise. The 7.0.1 oracle agrees on ordered bins and their cell membership. |
| `be701-ga-starter` (input only) | native fails on this input (D-2) | the default fails like native; `--correct-green-ampt-optional` writes -9999 for the two variables and records the correction |

Evidence: `evidence/d4-partition/schedule-check-*-702.json`, `evidence/d4-partition/native-*-702-runs.jsonl`, `evidence/regions-r2/`, `evidence/residuals-r2/`. Reproduce: `stage2_corrections` tests `hecras_workers_match_native_7_0_2` (`RAS_PREPROCESS_D4_FIXTURES`) and `green_ampt_optional_correction` (`RAS_PREPROCESS_D2_FIXTURE`); test `regions` (`RAS_PREPROCESS_REGIONS_FIXTURE`); `scripts/d4_partition/schedule_check.py`.

#### Calibration-region comparison and write-back

The engine emits regions in region ID order, then in the mesh index's bin order, with ascending cell IDs within each bin. This is the HEC-RAS 7.0.2 order. A HEC-RAS 7.0.1 comparison accepts a permutation only within the same bin of the same region. The comparison checks shapes, exact cell membership and the sequence of region and bin IDs. All other region datasets require byte equality. The report keeps `bitwise` and `equivalent` as distinct fields. Use `--region-oracle-version 7.0.1` or `7.0.2` when a Mapper recompute left an older HDF version label.

Previously captured Bald Eagle g02 data have two 7.0.1 `Internal Cells` byte streams for the same 1,226 cells. The directly captured geometry used `native_worker_threads=1` and its row order differs from the 7.0.2 order. The other capture used Mapper. The pinned run retains a different order from the 7.0.2 order. Repeated captures through one producer with the same worker settings are required to establish repeatability under those settings. See [the Bald Eagle qualification record](https://github.com/gpt-cmdr/ras-commander-fast-preprocess/pull/10).

The retained Bald Eagle g01/g02/g03/g09/g13 7.0.1 oracles match under the ordered-bin rule. Each differs only in `Internal Cells`. In 7.0.2, all eight region datasets for these five geometries and Muncie g04 match bitwise. The g02 7.0.2 comparison uses the native dataset hashes retained in the qualification receipt. Both versions of g11 and g12 have a base calibration table and no calibration regions. All emitted 2D flow-area datasets match their native references in these Bald Eagle checks and the Muncie g04 check.

On the Upper Guadalupe 3 7.0.2 oracle (292,677 real cells), the HDF-source polygon has 1,062,037 vertices and all eight region datasets match bitwise, including 44,839 internal cells, 71,401 internal faces and 57,908 external faces. The retained 7.0.1 oracle has identical region inputs, topology and seven of the output datasets. Its 44,839 internal cells match by the ordered-bin rule. The 7.0.2 plain-text geometry gives the same membership and matches seven datasets bitwise. In `Polygon Points`, 522 of 2,124,074 coordinates differ by one ULP (a maximum difference of about `1.86e-9` US survey feet), consistent with the 15-digit coordinate export in the 6.3.1 text geometry. On the 7.0.2 HDF source, all 12 emitted 2D flow-area tables match the unmodified engine bitwise. The five pre-existing flow-area differences against this native HDF reproduce in both builds. Indexed clipping also matches the unmodified clipper bitwise on all 83 station intervals from 127 sampled internal and external face polylines against the full 1,062,037-vertex region. A separate native 7.0.2 Bald Eagle g09 fixture with Multiple Face Mann n enabled matches all 20 emitted flow-area datasets.

The [write-back script](../scripts/hdf_writeback.py) writes region tables into an existing, complete staged HDF after validating the group, preserving its layouts and checking the exact readback. It passes the target HDF5 compound datatype to the low-level write so that full-width strings in `Attributes` and `Calibration Table` retain their final byte.

Native HEC-RAS 7.0.2 plan compute recomputed and replaced `Internal Cells`, `Internal Faces` and `External Faces` during `CompletePreprocess` (`Writing Geometry...`) on Upper Guadalupe 3 and Muncie g04. Upper Guadalupe 3 still logged `UPGU3_2DArea: Mesh property tables are current.` The staged write-back receipt verifies what was written before native execution. Native subsequently supplies these three membership tables at solver handoff.

## 5. HEC-RAS 7.0.2 qualification

Workstream U (status) recomputed the 7.0.1 oracles' exact inputs with 7.0.2 (`C:\Program Files (x86)\HEC\HEC-RAS\7.0.2`), using RAS Commander at `d80e45ace`. Between the two installs 37 of 281 files differ, `RAS Mapper.dll` among them (`scripts/qual_702/evidence/install-diff-701-702.json`), so identity was tested rather than assumed.

| Case | 7.0.2 runs | 7.0.2 vs 7.0.1, 2D datasets | Engine vs 7.0.2 (bundle) |
|---|---:|---|---|
| Scott AFB | 3 | bitwise 28/28, all runs | bitwise 12/12 |
| Upper Guadalupe 3 | 4 | r1 bitwise 34/34; r2–r4 differ on faces 477200, 567582 (N-2) | bitwise 17/17 (r1) |
| LWI ELC | 2 | bitwise 37/37 | 17/20, face 49594 only |
| Cummins 10 m | 2 | bitwise 28/28 (7.0.2 keeps 1.486 on SI) | bitwise 12/12 |
| Muncie g02 | 1 + 1 fresh 7.0.2 PC HDF | bitwise 28/28 | bitwise 12/12 |
| Bald Eagle g09 | 1 + 1 fresh 7.0.2 PC HDF | bitwise 37/37 (the fresh HDF differs outside the 2D tables, in the 1D cross-section tables written by `Ras.exe`) | bitwise 20/20 |
| 16 L transplants | 1 each | bitwise 28/28 | bitwise 12/12 |
| 8 O cases | 1 each | bitwise against both 7.0.1 runs | bitwise |
| 7 ground-line systems cases | 3 each, identical | **differ in 9 datasets** (V-1); up to 206 faces, minima up to 7.49 ft apart; cells at most 0.036 ft | now bitwise 12/12 on the 5 then runnable (V) and on l1, l1t (W) |

Verdict: native 7.0.2 writes the same 2D geometry tables as 7.0.1 on every qualified model and on the 24 controlled cases without multi-member ground-line systems, apart from the N-2 tie runs. The one behaviour change is V-1. A side finding: `GeomPreprocessor.run_geometry_preprocessor("03")` on 7.0.2 made `Ras.exe` compute every plan of the project (Muncie p01, p03, p04; Bald Eagle stopped after 34 min), while 7.0.1 computed only p03. This is a RAS Commander candidate defect; it was not filed (U).

The archived native qualification cases and raw receipts are at a local work folder. The qualification runner stages new runs to the local `QUAL_ROOT`.

**Later 7.0.2 coverage.** The local `both` reruns match 7.0.1 in every 2D dataset tested. See the archived gap-sweep report for later 7.0.2 results on workstream B variants, Vermilion, and selected K cases. See the producer-location audit.

The HEC-RAS 7.0.2 change is listed by HEC in the [HEC-RAS 7.0.2 Release Notes, Resolved Issues](https://www.hec.usace.army.mil/confluence/rasdocs/rasrn/7.0.2/resolved-issues) as "Line Terrain Modifications Not Applying Profile In Multiple Systems". The page was checked on 2026-11-29; the item has no anchor of its own.

## 6. Native HEC-RAS defects and how the engine treats them

Full descriptions: [native-defects.md](native-defects.md). The standing rule (maintainer, 2026-11-29): a defect HEC has fixed is followed, with a notice when the fix changes the result; a defect HEC has not fixed is copied by default, with its own opt-in correction flag. A correction that changes output is recorded in `corrections` (JSON report and `manifest.json`), on one stderr line, and in the root attribute `ras-commander Corrections` of a written HDF.

| ID | Stage | Defect | HEC status | Engine default | Correction | Evidence |
|---|---|---|---|---|---|---|
| V-1 | 1 (→ 3, 4) | 7.0.1 skips ground-line features after the first multi-member `System Name` system in face profiles | fixed in 7.0.2 (Resolved Issues) | follows 7.0.2; notice `hecras-7.0.1-groundline-system-name` with the layers. No 7.0.1 mode | — | bitwise against 7.0.2 on l1, l1b, l1bt, l1t, l2, l2t, l3t; real models carry no `System Name` field |
| W-1 | 1 (→ 3, 4) | rotated non-circular ellipse: rotated-frame crossing projected onto the unrotated face | not listed in 7.0.2 Resolved Issues; 7.0.1 and 7.0.2 identical on this path | copied, including GDI+ round-toward-negative binary32 arithmetic | `--correct-rotated-ellipse-crossings` (`hecras-rotated-ellipse-face-crossings`) | 5 cases bitwise against 7.0.2 |
| D-4 | 2 (runs in Stage 4) | Composite LC cell mask never cleared | not listed | copied: each thread's mask carried across the cells .NET `Parallel.For` hands that thread in 1,000-cell blocks (`CompositeMask::NativeStale { workers, processors }`); `--hecras-workers N` (default 1, any count) and `--hecras-processors P` (default 8); notice `hecras-composite-mask-worker-dependent` | `--correct-composite-mask` (`hecras-composite-mask-stale`) | 25 native 7.0.1 runs (`evidence/d4-partition/partition-rule-701.json`) and 20 native 7.0.2 runs on three geometries at limits 1–16 (R2, `schedule-check-*-702.json`): the schedule rule is bitwise with every run; the correction changes 2,184 of 18,066 cells on `clc` |
| D-5 | 2 | MFN polyline base table can drop `LCMann` overrides on a network share | Location-dependent in 7.0.1 and 7.0.2 | `MfnBaseOverrides::Applied` follows local-disk HEC-RAS | `--hecras-network-share-mfn-drop` approximates Mapper on the share | Three changed face datasets on archived `both`; `mfn` matches |
| L-1 | 3 | long-face (> 1,000 points) integration race | — | deterministic serial integration | `hecras-long-face-integration-race` | Vermilion: 7.0.2 repeats differ on the same six long faces implicated by 7.0.1 |
| N-1 | 1 (→ 3, 4) | control-point quadtree race in polygon and ground-line modifications | — | uncorrupted single-threaded result | none | Scott AFB 15 + 4 runs; Muncie `q_1100_after`; l1b 7.0.1 control run c2 (60 faces, 36 cells) |
| N-2 | 1 | tile-piece order depends on thread scheduling | — | ascending tile index (equals the managed 1-worker pool) | — | Upper Guadalupe 3 runs |
| N-3 | 4 | stitch-edge order uses a process-assigned CLR type id | — | fitted K(9) = 0x132F8B16 | — | Scott AFB 7808; Vermilion 6 cells |
| D-1 | 2 | `Property Tables LC Hash` never reported current | — | hash emitted; currency rule under P1.5 | — | — |
| D-2 | 2 | Green-Ampt optional variables treated as mandatory | not listed | copied: fails like native, and the error names the flag | `--correct-green-ampt-optional` (`hecras-green-ampt-optional-mandatory`) | `ga` variant fails natively; `be701-ga-starter` test (R2) |
| D-3 | 2 | calibration-region priority differs between code paths | — | copied per path; closed in R2 (no single intended order to correct to) | — | no fixture with overlapping calibration regions in the polyline path |

**Stage 2 defaults.** Workstream X aligned the CLI and library with the then-current oracles. The D-5 location study changed the default to apply the MFN base overrides on 2026-11-30. `Stage2Options::native_compatible()` aliases `default()`; `Stage2Options::corrected()` selects the fresh Composite LC mask. The hidden `--mode corrected` enables that same mask and uses root units by default. The producer-location audit records both local references and the H: reproduction.

**D-4 at every worker count (2026-12-01, R2).** The partition is .NET Framework `Parallel.For` range partitioning over the native parallel loop blocks of 1,000 cells:
- the blocks are cut into ranges of ⌊blocks / ProcessorCount⌋ blocks;
- there are W + 1 workers (the pool limit plus the calling thread), and worker k starts in range k mod ranges;
- each request takes 1, 2, 4, … up to 16 blocks;
- each thread's mask is carried across all its blocks.

This reproduces every native 7.0.2 run measured (`clc` at 4–8, 12 and 16; g01 at 4–16; g02 at 1–16), so the refusal above 4 workers is lifted. Two limits remain:
- the processor count could not be varied natively, because .NET Framework ignores `DOTNET_PROCESSOR_COUNT`;
- the 1,000-cell block is measured on one cell count.

The paragraph below records the earlier state.

**D-4 partition (2026-11-29, X).** X kept workstream B's rule of a fresh mask every 4,000 cells and stated it as reproduced for 1 to 4 workers. That was measured on `clc` only, where no 4,000-cell boundary changes the output. Native reruns through RAS Commander show that at worker limits 1 to 4 native carries one mask through every real cell. On g01 with Composite LC and MFN the 4,000-cell rule failed at cells 68,000 and 68,001; the one-mask rule is bitwise there at limits 1, 2, 4 and 8. The engine default is now one mask, computed in parallel with the same result. The notice, README and [native-defects.md](native-defects.md) state the measured scope (Bald Eagle geometries, one 8-CPU host) and that native values may differ for another geometry. Repeated native runs were bitwise identical at every limit. Open: the rule above 4 workers (5–8 start a second mask at cell 10,000 on `clc`; 16 differs again) and a model other than Bald Eagle. ras-commander's `ras_commander/geom/_rust_preprocess.py` (branch on a local work folder, `245d71bc0`) still passes `--mode`; exposing the two flags is a follow-up there.

**Related behaviours that are not defects.** Vermilion's 1000 (infiltration) and 0 (percent impervious) values are the model's calibration regions (P). The `External Dependencies` layer fallback (P). The US conveyance constant 1.486 on SI geometry (J; candidate "D-6", not registered).

## 7. Known residual differences and open items

| Item | Case | Difference | Status | Question |
|---|---|---|---|---|
| Vermilion cell 68803 | RM-04 | D-7 reproduces native's flagged edges in the Stage 2 containment TIN. Infiltration parameters are bitwise. | closed | [R2b comparison](../evidence/residuals-r2b/fullcmp-ve-r2b.json) |
| Vermilion long faces | RM-04 | Six area tables and five centroids against 7.0.1 | confirmed native race (L-1). Serial integration is the qualification reference | [7.0.2 repeat comparison](#34-lwi-vermilion) |
| Composite LC on coarse land cover | S-1 lc120 | D-8 reproduces the native GeoTIFF tile omission. All compared datasets are bitwise, including the 60 previously differing Manning's n values. | closed | [R2b comparison](../evidence/residuals-r2b/fullcmp-lc120-r2b.json) |
| Region `Internal Cells` order | Muncie g04, Bald Eagle g11 | The engine reproduces native 7.0.2 bin order and sorts cell IDs within each bin. Native 7.0.1 preserves the same bin order and membership, with variable row order within each bin. | bitwise in both tested 7.0.2 Muncie runs. 7.0.1 within-bin order differs | [R2-1 test](../crates/ras-preprocess-cli/tests/regions.rs) |
| N-3 type id | RM-01, RM-04 | t is fitted (9, 10 and 15 indistinguishable), not established | another host flow could change order-sensitive stitch cells by a few pixels | Q-1 |
| Override sub-raster | — | sub-raster refuted on three oracles; not implemented | no oracle shows it | S-1 / M.3 follow-up |
| Regions across areas | S-2 case | shared walk start across areas tested on one region in one case; family regions across areas not tested separately | partly covered | S-2 |
| Weise units | RM-22 | root SI, some table attributes ft | unresolved | — |
| Cummins SI constant | RM-05 | native uses 1.486 on SI; not confirmed against a GUI recompute | open ([native-defects.md](native-defects.md)) | — |
| Weise producer endpoints | RM-22 | Mapper and PC paths differ by up to 4.9e-6 m at equal-station ties (pre-PR #895) | explained (sort); both reproduced | — |

Closed residuals, for reference: ELC face 49594 (R2: equal-station re-injection from the crossing state), D-4 above 4 workers (R2: `Parallel.For` schedule), be-g01-clcmfn cells 68,000 and 68,001 (one-mask D-4 rule, 2026-11-29), Bald Eagle g03 region ties (S), Scott AFB 7808 and bracket stations (M, N), Upper Guadalupe 567582 and 618300 (M), `o_g4t` face 32 (R), ELC face 28470 and Stage 2 polygon containment (R), Vermilion stitch cells (Q), Vermilion cell 143347 (R), MFN clip (S), Chippewa layer lookup (P).

## 8. Coverage gaps

What has **not** been validated against native output:

**2D structures (S1).** Coverage gaps include 2D-bridge families of curves, skewed, multi-segment and non-georeferenced 2D bridges, and IBC field rules with more than one SA/2D connection. The Muncie laterals have a 7.0.2 solver handoff in [Mixed topology diagnostics](#mixed-topology-diagnostics).

**Geometry scope.** Mixed river geometries outside the qualified 7.0.2 single-reach and single-mesh layout and pre-7.0.2 1D tables are unqualified, as are inline structures with culverts, HTAB overrides or rating families, bridges outside the [flat-soffit scope](#flat-soffit-bridge-preprocessing), unqualified culverts and multiple openings, SA connections with culverts, `Use RC Family` rating families, or bridge modes, storage-area association tables outside the [qualified layout](#33-lwi-east-louisiana-coastal-lwi-elc-g03), storage-area-only geometries without cross sections or 2D flow areas, pump stations outside qualified 7.0.2 pipe and 1D-only layouts, pipe networks in 7.0.1 or 6.x layouts, pumps with a 2D-area end but no stored centerline, and pipe-node sampling on ground-line or ellipse terrain modifications. The engine refuses these outside the qualified [storage-to-storage box culvert](#storage-to-storage-box-culvert-rating-family) and [single storage-to-2D weir](#storage-connection-and-internal-2d-bridge-rating-families) forms. The stage-C pump records (`GeomPreprocess`) are verified but not written. Scope detection uses HDF tables or, where supported, plain-text records; its detection is checked against HEC-RAS 6.2 to 7.0.1 example geometry HDFs, the plain-text fallback only against synthetic text. Pipe networks have no plain-text form, so a pipe network is not detected in an HDF without its tables.

**Versions.**
- HEC-RAS versions other than 7.0.1 and 7.0.2. The 6.6 lane was dropped by maintainer decision (2026-11-28); 6.6 geometry HDFs store no face profiles, so Stage 1 cannot be compared there. Geometry with another `File Version` is processed with a warning.
- 7.0.1 natives of the Muncie W cases (`w_rot`, `w_edge`, `w_multi`); 7.0.1/7.0.2 identity on the rotated-ellipse W-1 path is now directly verified on the public `Chippewa_2D` CI fixture (7 W-1 faces, 28/28 2D datasets identical between 7.0.1 and 7.0.2) in addition to `l1`/`l1t`.
- 7.0.2 runs of the Stage 2 fixtures other than `both` and the K cases, beyond the later gap sweep.

**Rotated ellipses (W-1).**
- Angles below about 0.002°, and the angle -234.045182°, where the study models GDI+ sin and cos as one ulp off; 0.01° and 0.033° are bitwise.
- The exact float tangent (zero binary32 discriminant): an error by design, as native throws and writes no tables. Not reached by any fixture.
- A first face vertex within about 1e-5 ft of the perimeter (first-order start nudge instead of native's three-iteration projection). Not observed.
- GDI+ round-toward-negative semantics on Windows builds other than the one measured.

#### Phase 3 encroachment and legacy levee

Phase 3 admission covers one modification layer and one feature. The
`Example2DFloodway` references cover a cached `Encroachment Polygon` with
unavailable results references and a legacy `Levee1` with trapezoidal
control sections. Both use `SetIfHigher`. The cached polygon uses its
stored TIN for Stage 1 crossings and Stage 4 terrain evaluation.

For the qualified legacy levee, the engine reads the stored centerline
profile and control-section lines and trapezoids from the terrain HDF.
It builds five ribbons, adds vertices at profile stations, and triangulates
the strips between ribbons. Stage 1 uses a footprint based on the maximum
control-section reach. The TIN supplies the modification elevations to
the Stage 1 profile and Stage 4 raster evaluation over the source terrain.
See the [HEC-RAS 7.0 Mapper terrain-modification manual](https://www.hec.usace.army.mil/confluence/rasdocs/rmum/7.0/terrain-modification).

The authored path applies to a US-customary single-part feature with a
complete finite crest profile, interior trapezoidal sections, and no
elevation control points. An existing `*.levee1.json` retains precedence
and is checked against the terrain SHA-256, layer and release. The authored
case requires only the terrain, rasmap, and geometry inputs.

RAS Commander accepted the native 7.0.2 unsteady captures for the
`Example2DFloodway.g01` / `p02` baseline and both modified copies. The
captures use the same projected US survey foot mesh and include 34 2D
datasets each. Each modification changed ten hydraulic datasets. The
engine regenerated 12 Stage 1?4 products, including all ten changed
datasets. These products and the 22 datasets inherited from the input
geometry matched the fresh native captures bitwise.

The initial 6.6-to-7.0.2 upgrade changed 25 of 309 cached-case perimeter
vertices by at most `6.26 ? 10??` US survey ft. RAS Commander
flagged the changed perimeter. Native 7.0.2 and the engine were then run
from byte-identical copies of the already upgraded text geometry and HDF.
The accepted native captures preserved the bound perimeter bitwise.

| 7.0.2 replay | Bitwise products | Stage 1 face profiles | Stage 2 cell Manning?s n | Stage 3 face area curves | Stage 4 cell volume curves | Face-point elevations |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Baseline | 12 / 12 | 26,654 / 26,654 | 13,093 / 13,093 | 26,654 / 26,654 | 13,093 / 13,093 | 14,378 / 14,378 |
| Cached `Encroachment Polygon` | 12 / 12 | 26,654 / 26,654 | 13,093 / 13,093 | 26,654 / 26,654 | 13,093 / 13,093 | 14,378 / 14,378 |
| `Levee1`, built from authored HDF without a companion | 12 / 12 | 26,654 / 26,654 | 13,093 / 13,093 | 26,654 / 26,654 | 13,093 / 13,093 | 14,378 / 14,378 |

The stored encroachment TIN has 106 vertices and 143 triangles. The
authored levee TIN matches all 46 ordered XYZ vertices and all 66 ordered
triangles of the retained 7.0.2 TIN bitwise. Its maximum control-section
reach is 64 ft. Stage 1 obstructs 18 faces. Run the CLI regression with
`RAS_PREPROCESS_LEVEE1_FIXTURE` set to the retained native-geometry project
directory staged without the companion JSON. The [terrain gap audit](known-gaps.md#deferred-terrain-modification-qualification)
lists remaining crossing witnesses and refused forms.

The earlier paired native-geometry and engine-geometry solver runs used
the prepared levee TIN and covered the first hour of unsteady plan `p02`
using HEC-RAS 7.0.2. All 12 engine
geometry products reached each solver unchanged. For each modification,
107 of 107 unsteady result datasets matched bitwise. The full-duration
native encroachment control reached its runtime limit.

The tutorial?s results-driven `p03` encroachment generation remains outside
this qualification. Earlier HEC-RAS releases provide supplementary evidence.
[HEC 2D floodway tutorial](https://www.hec.usace.army.mil/confluence/rasdocs/hgt/latest/tutorials/2d-unsteady-flow/floodway-encroachment-analysis-2d)

**Terrain modification forms refused or untested.**
- Refused forms include results-driven encroachments, unprepared legacy levees, mixed Phase 3 modification stacks, and multi-part polygons with `Use ShapeFile Z Elevations` (native throws `IndexOutOfRangeException`) or terrain-sampled `Generate Boundary Elevations`; single-part shape-file-Z polygons missing finite Z coordinates when `Generate Boundary Elevations = 0`; named ground-line systems whose layer has control points; boundary elevations sampled from the terrain under 6.6.
- Bosque's clone terrain with `ElevRectangles` (SetValue lake): the clone link is now followed, but no native oracle exists (> 2 h native).
- The seven K-only cases have not been rerun since workstream K.

**Stage 2.**
- D-2 and D-3 are decided (R2). Overlapping calibration regions in the D-3 polyline path have no fixture. The D-2 corrected tables have no native reference, because native writes none.
- Green-Ampt starter layers (native fails); raster-backed sediment layers, porosity and spiral intensity.
- Composite LC at scale and on models other than Bald Eagle (Cummins with Composite LC: native-defects open item 2).
- The D-4 schedule rule is measured on Bald Eagle g09 (`clc`), g01 and g02, on one 8-CPU host. Other processor counts are not measured, nor is the 1,000-cell block on cell counts other than 18,066.
- Family calibration regions spanning several areas. Manning's n region membership across areas is measured (R2).
- Exact serialization of native 7.0.1 within-bin `Internal Cells` order, multipart Manning's n regions, and further coverage of geometries with several regions.

**Mesh and scale.**
- Long faces in a controlled fixture: only Vermilion has faces over 1,000 points, and its native output is racy; the Rust path is qualified on synthetic long faces (`long_faces.rs`).
- Pyramid levels above 0: Cummins 1 m (432 cells) and Tickfaw (40) only.
- Large models with several 2D areas or several terrain sources at eBFE scale; Bayou Teche, Lower Grand and East Galveston Bay have no oracle.
- Cases that failed natively (Amite WA1, WA3, WA4, WA5, USGS Ithaca, Bosque) or lacked source data (Chappepeela, Bayou Teche impervious, Vermilion g01 archive).

**Solver and integration.**
- Solver runs only on Ether Hollow p01 and Bald Eagle p03, on 7.0.1, without terrain modifications; none on 7.0.2, none with Rust Stage 1 products from a modified terrain, none with a design-storm or rain-on-grid plan other than the D-4 test, none with Green-Ampt or Deficit & Constant.
- Write-back that changes a dataset's row count.
- 7.0.2 plan-compute workflows, given the all-plans `Ras.exe` finding.

**Regression currency.** The last full sweep (41 K/L, 19 J, 22 families, 8 O, four real models) was on the workstream T binary. V, W and X reran only subsets. The one-mask D-4 build was checked on the 13-case X set, both J Composite LC cases and the full test suite. It changes output only where Composite LC is on and a 4,000-cell boundary changes a cell; among the recorded cases that is be-g01-clcmfn alone.

### Multiple-opening authored geometry

The cross-section crate reads `Geometry/Structures/Multiple Opening Attributes` in authored
order and resolves its `Structure ID` to the parent structure. Each opening has its own upstream
and downstream stagnation limits. Adjacent ranges can overlap. `MULTOPEN.g02` contains a
five-barrel culvert opening and two bridge openings at Beaver Creek, Kentwood, river station 5.4.
The geometry bytes in the 6.6 and 7.0 example archives are identical.
[HEC-RAS Applications Guide, Multiple Openings](https://www.hec.usace.army.mil/confluence/rasdocs/rasappguide/latest/multiple-openings-example-5)

Two independent HEC-RAS 7.0.2 preprocessing runs used RAS Commander with the pinned Wine image
and a staged unsteady plan referencing the stock geometry. Both runs generated the 1D tables
from scratch. The 70 compared geometry datasets matched bitwise across the runs. The native
structure output has one rating family with 50 free-flow points, 50 submerged curves and
1,137 stored rows. The crossing adds one solver node and no auxiliary cross-section row.

The Rust diagnostics compare the solver connectivity and eight internal bridge-face profiles
with native output. The bridge candidate reader pairs each face with its authored opening
and method coefficients. The experimental reader also accepts level lid panels
separated by gaps in the lid profile. A single-crossing candidate read isolates
the selected bridge records from other structures in the geometry.
The candidates initially use the crossing's whole approaches and
roadway. Combining them requires partitioning those sections at the trial stagnation stations.
The free-flow grid comparison uses discharge endpoints from the native
reference. For the stock example, all 50 submerged tailwaters match with the lower endpoint
computed from the downstream geometry and first nonzero free-flow discharge. The upper
endpoint uses the last native free-flow headwater. Reducing the authored headwater limit
from 220.5 ft to 215.0 ft produced a single-segment discharge grid and an 800-row family. That
variant generated its tables before the unsteady solver exceeded the reduced rating range.
The experimental submerged curve sampler starts each curve at its zero-flow tailwater.
Each positive-discharge headwater is the greater of the hydraulic result and the preceding
stored headwater plus 0.01 ft, with the increment evaluated in binary32. Free-flow curves
use dip cleanup and retain their plateaus.
All cross-section property, flow distribution, and reach-cell datasets match the stock
reference bitwise. Reach-cell grids start at the lowest ground at either endpoint.
A levee can raise the section table's invert above that ground without raising the
reach-cell floor. A levee that truncates the evaluated profile also ends the wet run
below its crest, even when the next authored point beyond the levee is lower.

For an experimental frozen partition, call `reconcile_opening_activation` after
the opening balance to check whether any opening can start to flow at the
combined upstream energy. It probes each opening at the smallest flow
supported by the balance evaluator and uses the supplied invert energy when
that probe is unavailable. It returns a replacement allocation only when the
set of flowing openings changes, total discharge is conserved, and the
opening energies balance. The evaluator supplies the receiving state and
keeps the masks and roadway geometry fixed during the check.

The initial opening-flow calculation uses wetted areas at the projected stage.
Kentwood's main bridge receives all the initial flow at 207 ft, and all three
openings receive flow at 214 ft. The headwater calculation uses the full upstream
approach and the flow-weighted opening energies. Its inversion test uses an
unsteady reference stage and synthetic opening energies with the same mean.
[HEC-RAS computational procedure](https://www.hec.usace.army.mil/confluence/rasdocs/ras1dtechref/6.1/modeling-multiple-bridge-and-culvert-openings/multiple-opening-approach/computational-procedure-for-multiple-openings)

The relief bridge face lies entirely in the right overbank. Its hydraulic
evaluation retains the authored bank stations so conveyance stays in the right
overbank. The trial flow adjustment shares the culvert solver's reference-opening
discharge limits and recomputes the residual after adjusting the other openings.

The combined range diagnostic shares the culvert range search. It takes
the combined opening area, roadway discharge at trial elevations, and the
crossing's stage and energy at trial discharges. Trials used for the upper
headwater limit also contribute to the lower energy bracket. The Kentwood
discharge endpoints still come from the reference in the grid comparison.

The requested free-flow point count defines the discharge grid. When a trial
headwater reaches the maximum headwater, the stored curve ends before that
trial. The retained points keep their original discharge coordinates. Headwater dips
are flattened to the preceding level after this cutoff.

The experimental pier reader retains the upstream and downstream width profiles,
including shoulders defined by two widths at the same elevation. The hydraulic
face builder still requires piers with constant width through the soffit.

The balance starts with a trial elevation that wets all eligible openings.
If a second, lower elevation is needed, the higher trial seeds the flow–energy
history before the lower split is evaluated. At culvert-only crossings,
the seed sums the wetted area one barrel at a time in binary32. It divides
the total discharge by the combined inlet area, then multiplies that velocity
by each group's inlet area.

The experimental discharge balance checks whether a dry opening can carry
flow. The fast update accepts an energy spread at or below 0.05 ft and uses
the requested discharge when weighting the target energy. The history
fallback requires a spread below 0.05 ft. Before each history update it
weights the latest evaluated opening energies by their participating
discharges to set the next starting energy. For a fresh rating point, the controller
checks the wetting split before entering the history pass. The balance assigns
the reference opening the residual discharge and keeps the best eligible trial, including the
initial wetting trials. Retained unsteady Kentwood replays at free-flow rows 42 and 49
met the energy-spread criterion with diagnostic opening sections. Both
headwaters still differ from the reference. The roadway and receiving-state
inputs remain under qualification.

The final sectional projection uses a separate discharge-weighted reduction
in opening order. It uses binary32 arithmetic and excludes dry openings and
discharges at or below 0.01 cfs. The projection takes the accepted discharges
as inputs and uses the combined energy as its starting value.

The experimental single-active-opening partition uses the authored bounds
on each interior side of the opening and the surveyed section end on each
exterior side. With only one authored opening, both ends are exterior.
The approach profiles retain their surveyed stations and banks. Ground
outside the partition is ineffective, and existing ineffective blocks are
clipped to the retained interval.
When adjacent opening limits meet on both approaches, the experimental
fixed partition can prepare every opening using those shared interior
stations before evaluating trial discharges.

When adjacent limits overlap, as at Kentwood (culvert and main bridge share
310–390 ft, main and relief bridges share 700–880 ft on both approaches), the
experimental stagnation search lets each interior stagnation point float inside the
overlap. At a trial water surface it places the point where the approach's conveyance
from its left end, divided by the whole section's conveyance, equals the discharge
fraction of the openings to its left. A bisection on station finds the point to
0.01 ft. If the residual does not change sign across the overlap, the point stays at
the nearer limit. Gaps between limits, and overlaps that would cover a whole opening,
are refused. Meeting limits reproduce the fixed partition.

`CrossingEvaluator::solve` composes one whole-crossing point. It computes the
receiving state (critical, or a tailwater above critical), the wetting trials, the
stagnation partition, and per-opening solves on the partitioned strips. Culvert
openings use their barrels and an optional local roadway; bridge openings use the
bridge solver on direct opening approaches. It then runs the energy balance, the
activation check and the combined headwater on the whole upstream approach. The
stagnation points are relocated for the balanced split (upstream at the headwater,
downstream at the receiving stage), and the passes repeat until no station moves more
than 0.1 ft. The range search, free-flow sampler and submerged sampler can run on these
solves. `read_authored_crossing` assembles the inputs from authored geometry. On the
retained 7.0.1 authored Kentwood geometry, points at 1,000 to 30,000 cfs conserve
discharge and balance within 0.05 ft. Below the 216.4 ft ineffective areas at RS 5.41,
which cover both upstream overlaps, the stagnation points stay at a limit. At
30,000 cfs (headwater 217.84 ft) the main/relief point moves inside its overlap. The
culvert opening has no local roadway segment yet, and each bridge opening still uses the
crossing's whole roadway.

**Comparison with the retained 7.0.2 rating families.** `CrossingEvaluator` was compared
with the retained 7.0.2 families for `beaver.g02.hdf` (`Info` 51 x 2, `Values` 1,137 x 2) and its
215 ft headwater-limit variant `beaver-hw215.g02.hdf` (`Values` 800 x 2). The comparison ran the pure Rust evaluator
on the native free-flow discharge grid and the generated submerged tailwater requests. The
positive-discharge grid of each submerged curve was taken from the native table, because
the per-tailwater range search is not implemented. Counts are bitwise headwater matches.

| Family | Free-flow rows (of 49) | Submerged rows (of positive-flow rows) | Submerged curves (of 50) | Packed rows (of total) | Largest free-flow error | Largest submerged error |
|---|---|---|---|---|---|---|
| `beaver.g02.hdf` | 0 | 23 of 1,037 | 0 | 74 of 1,137 | 2.04 ft | 1.92 ft |
| `beaver-hw215.g02.hdf` | 2 | 34 of 700 | 0 | 87 of 800 | 0.36 ft | 0.27 ft |

The packed count adds the zero-flow free-flow row (bitwise)
and the 50 zero-flow submerged tailwater labels (bitwise) to the matched rows. The free-flow
discharge grids and tailwater labels match bitwise. The headwaters do not, so neither family
is reproduced.

Where the differences begin:

- **Single main bridge (free-flow rows 1 to 9 of the stock family, rows 1 to 16 of the 215 ft
  variant).** Only the main bridge flows. The headwater is within 0.003 ft (stock) and
  0.002 ft (215 ft variant) of native, and rows 4 and 12 of the 215 ft variant are bitwise.
  The 215 ft opening energies differ from the energies implied by the native headwaters by up
  to 0.007 ft with no consistent sign, while the headwater conversion on the whole approach
  holds a flat band, so only some of those energies land on the native bits. Varying the
  stagnation placement, the receiving stage, the friction method, the critical state of the
  stage conversion, and carrying the bridge standard-step seeds between calls produced no further bitwise rows. Below 216.4 ft the
  ineffective areas make the strips irrelevant to the result, which rules the stagnation
  stations out for these rows.
- **Culvert and relief bridge activation (stock rows 11 to 29, 215 ft variant rows 17 to 49).**
  The headwater differs by 0.03 to 0.36 ft. Moving the stagnation stations between their
  limits, or ignoring ineffective areas, leaves the error unchanged to four decimals, so the
  difference lies in the opening laws or the discharge allocation, not in the partition.
- **Pressure flow and roadway overflow (stock rows 30 to 49).** The native headwater jumps from
  215.02 ft to 216.64 ft between rows 30 and 31. The bridge solves are discontinuous at the
  pressure transition, the opening balance does not converge on five of those rows, and the
  evaluator plateaus near 214.7 ft. Clipping each bridge's roadway to its own stagnation strip
  improved some rows and worsened others, so it was not adopted.

Stock free-flow row 10 (4,721 cfs) previously ended with `no eligible multiple-opening
allocation`: the relief bridge's invert (211.60 ft) lies barely below the main bridge energy
(211.601 ft), so the balance never accepted a trial. The balance now falls back to the trial
with the smallest energy spread, and the activation check settles the flowing set. That row
now solves (headwater error 0.002 ft), and four submerged solves of the 215 ft variant that
failed the same way now complete. The `native_tables` tests
`multiple_opening_free_flow_parity_is_pinned` and
`multiple_opening_submerged_parity_is_pinned_for_the_first_curves` pin these counts by
default. The whole-family tests are `#[ignore]`d because each takes several minutes in a debug
build (`cargo test --test native_tables -- --ignored`).

The `multiple-openings` refusal remains in effect. Full qualification requires generating the
combined rating family from authored geometry, including its hydraulic range, flow allocation
among openings, and headwater at each free-flow and submerged point. It also requires a solver
run using the generated tables. Native 6.6 and 6.4.1 equivalence remains open.

## 9. ras-commander harness runs

`GeomPreprocessor.validate_rust_equivalence` (ras-commander commit `245d71bc0`, branch at a local work folder; not in the shared a local work folder checkout at the time of workstream U) runs native HEC-RAS and the engine on the same geometry through RAS Commander and compares 28 datasets. Live runs on Muncie g02, reported by the maintainer. Engine binaries: `f0a8b24` and `45a5804`, both clean builds.

| ID | Geometry | Native | Result | Verdict |
|---|---|---|---|---|
| H-01 | Muncie g02 | 7.0.1 | 28/28 datasets bitwise | equivalent |
| H-02 | Muncie g02 | 7.0.2, default selection, on a 7.0.1-converted copy | 28/28 bitwise | equivalent |
| H-03 | Muncie g02 with a levee layer: a 2-member `System Name` system plus a lone levee | 7.0.1 | V-1 notice fired; 19 bitwise and 9 expected differences (155 faces, 51 face points, 32 cells, 0 unexplained) | equivalent |
| H-04 | H-03 geometry | 7.0.2 | 28/28 bitwise | equivalent |
| H-05 | Muncie g02 with a rotated ellipse, correction requested | 7.0.1 | uncorrected output 28/28 bitwise; the corrected run changed 32 face profiles (up to 42.08 ft) and 8 cells | equivalent |
| H-06 | JunctionHydraulics g03 (`RasExamples`, structure-free; plan 04) | 7.0.2, geometry-only plan compute | 27/27 1D datasets bitwise (36,821 values); 3 reaches, 12 sections, 1 junction | equivalent |
| H-07 | Davis g02 (`RasExamples`, converted to 7.0.2; pump station allowed for validation) | 7.0.2, RAS Mapper (2D) and forced `RasProcess.compute_geometry` (pipes) | 56 2D and 31 pipe datasets bitwise (133,736 pipe values) | equivalent |
| H-08 | West Fork Calcasieu structure-free variant `WF_xs_702_a` (runnable copy, `runnable_copy.py` plans 01 and 02) | 7.0.2, geometry-only plan compute (679 s) | 27/27 1D datasets bitwise (182,018,577 values); 24 reaches, 1,808 sections, 10 junctions | equivalent |
| H-09 | Lateral Structure Overflow Weir, LatMultXS g01 (`RasExamples`, plan 01; copy pruned to plan 01; converted to 7.0.2) | 7.0.2, geometry-only plan compute | 25 1D datasets, 41 connectivity datasets (including `Polygon Area`) and the attributes of 6 connectivity groups bitwise (332,926 values); stored connectivity removed on both sides first and rebuilt by both | equivalent |
| H-10 | Davis g02 (`RasExamples`, copy pruned to the plan using g02, converted to 7.0.2), no override | 7.0.2, RAS Mapper (2D) and forced `RasProcess.compute_geometry` (pipes, pumps) | 56 2D, 31 pipe and 1 pump dataset (`Outlet Cells`) bitwise; pump cells seeded invalid on both sides first and rebuilt by both | equivalent |

H-06 to H-08 (2026-12-01) used ras-commander branch `feat/experimental-rust-preprocess` (a local work folder) and the integration engine build of `feat/integration-1d-pipes`, with `RAS_COMMANDER_PREPROCESS_SCRIPTS` set to this checkout's `scripts/`. The harness writes the 1D and pipe tables through `scripts/xs_tables/write_back.py` and `scripts/pipe_networks/write_back.py`, and compares each written dataset with native.

H-09 and H-10 (2026-12-01) used ras-commander `feat/experimental-rust-preprocess` at `effb65b97` and this branch's engine at `bd8572d` (SHA-256 `829b3878…749c5087`), one job at a time on D:. They are the first harness runs with storage areas, a lateral structure and the compiled connectivity (S2) and with a qualified pump station (P1).

H-03 and H-04 reproduce, on a fresh geometry, the V-1 behaviour of: the 9 differing datasets are the 9 that differ between the native releases. H-05 confirms on 7.0.1 what W showed on 7.0.2: the default copies W-1 and the correction changes only the faces it should.

## 10. Conflicts and missing records

1. **Workstream L wording corrected later.** L listed Upper Guadalupe face 618300 as outside every modification and Scott AFB cell 7808 as a TIN-error cell. M showed 618300 is obstructed by `Channels` feature 95 and that 7808's flags (17) are stitch TIN plus masked no-data.
2. **Superseded results.** U records the engine as differing from 7.0.2 on the 7 systems cases and reproducing 7.0.1; V and W supersede this. The "41/41 K/L bitwise" of workstreams N–T is against 7.0.1 oracles; after V, five of those cases (l1b, l1bt, l2, l2t, l3t) are bitwise against 7.0.2 and differ from their 7.0.1 oracles by design.
3. **Managed-pool determinism.** N found the 1-worker managed pool repeatable on Upper Guadalupe (2 of 2 runs). U found 5 of 6 managed-pool runs, of both versions, departing from the oracle on tie faces, with another HEC-RAS workload on the host. The records do not resolve why.
4. **EnDMC oracle provenance.** L records the failed 7.0.1 ELC conversion. Workstream P used the local-disk EnDMC Mapper recompute A. The RM-03 recheck identifies that retained file by SHA-256 and verifies the retained 7.0.2 r1 file against its offload manifest. See [section 3.3](#33-lwi-east-louisiana-coastal-lwi-elc-g03) for the producer identities and dataset receipt. The earlier workstreams also used a local EnDMC Mapper recompute A for Vermilion.
5. **Harness records.** The runs have no evidence file in this repository, and the record does not say which engine binary served which run. `f0a8b24` predates rotated-ellipse support (workstream W, `45a5804`), so H-05 must have used `45a5804`. Both binaries predate `511fcb9`; X showed byte-identical bundles across that change.
6. **Conveyance constant on Weise.** Workstream A's table lists the Weise plan-compute producer with constant 1.0 (SI) and the Mapper producer with 1.486; J concludes native 7.0.1 uses 1.486 on SI "whichever path writes the tables". Weise does not discriminate the constant, so A's 1.0 entry is not evidence either way. Cummins 10 m is the only discriminating case.
7. **Cell counts on Cummins 10 m.** The oracle catalog lists 191,810 "cells with volume curves" (and D-4 cites 191,810 real cells); J, C and the parity records count 194,186 cells. The bases differ (real cells against all cell rows); neither record states the virtual-cell count.
8. **Cummins 1 m location.** The oracle was on a local work folder; the 2026-11-28 offload lists D:'s `ebfe` as "empty, becomes the local re-stage root", and the README refers to "the re-staged Cummins 1 m". The current location of `Cummins2D.g01.oracle-w1-1.hdf` is not stated in the repository.
9. **Workstream K cases outside the regression set.** `i_poly_set`, `i_poly_hi`, `i_poly_lo`, `j_straight_clamp`, `j_straight_full`, `i_levee2`, `i_levee3` (`evidence/terrain-mods/allcmp-k2.json`) are not in `evidence/terrain-mods-l/cases.json`, so no workstream after K reran them.
10. **J case count.** J reports 20 validated cases; later regressions use 19. The missing one is `ebfe-amite-wa2`, which has only a plan-compute oracle (`evidence/closure-t/regress-kl-j-t1.json`).

Resolved on 2026-11-29 and removed from this list: the X regression count (12 cases and 12 files in X; 13 in the rerun with `be701-ga-full`), the D-4 "reproduced for 1 to 4 workers" claim (one mask carried through every cell, now the engine rule; scope stated in the notice), and `ga-full` missing from the X regression (now run: bitwise).

## 11. Reproduction reference

### Fixtures and environment variables

| Env var | Default | Content | Tests |
|---|---|---|---|
| `FAST_PREPROCESS_ORACLE_ROOT` (`RAS_PREPROCESS_RESIDUALS_ROOT` accepted) | a local work folder | J/L real-model oracles | `residuals_m`, `stitch_order_q`, `cli` |
| `FAST_PREPROCESS_QUAL_ORACLE_ROOT` | a local work folder | Archived 7.0.2 qualification cases | `scripts/groundline_v/verify.py` |
| `RAS_PREPROCESS_STAGE1_ROOT` | a local work folder | `fixtures-c/*`, `evidence/weise-fresh/*` | `stage1_parity` |
| `RAS_PREPROCESS_STAGE4_FIXTURES` | a local work folder | Ether Hollow, Cummins 10 m, Weise, Bald Eagle | `ras-preprocess-stage4` `native_parity` |
| `RAS_PREPROCESS_STAGE3_FIXTURE` | `working/stage3-face-table-fixture/*` (ignored folder; copy it into a new worktree from the main checkout a local work folder) | Stage 3 dumps (`scripts/dump_stage3_fixture.py`) | `ras-preprocess-core` `native_parity`, `long_faces` |
| `RAS_PREPROCESS_PIPE_FIXTURES` | a local work folder | P1 7.0.2 pipe fixtures (Davis, BeaverLake) | pipes `native`, cli `scope` |
| `RAS_PREPROCESS_STRUCT_FIXTURES` | a local work folder | S1 7.0.2 2D-structure fixtures (Bald Eagle p01, p03, p04, p05, p18; Muncie p03, p04) | structures `native` |
| `RAS_PREPROCESS_STAGE2_FIXTURES` | a local work folder; `fixtures`; `fixtures-i`; `fixtures-d` | `be701-<variant>` | `stage2_parity`, `class_raster_fast`, `stage2_corrections` |
| `RAS_PREPROCESS_STAGE2_WEISE` | a local work folder | Weise 7.0.1 archive | `stage2_parity` |
| `RAS_PREPROCESS_ETHER_HOLLOW_G01` | a local work folder | Ether Hollow | `cli`, `ether_hollow`, hdf `fixtures` |
| `RAS_COMMANDER_EBFE_ROOT` | a local work folder | Cummins 10 m source | hdf `fixtures` |
| `RAS_PREPROCESS_ALL_FIXTURE` | a local work folder | staged Bald Eagle | `all_stages_bald_eagle_bitwise`, `all_sweep_matches_separate_stages` |
| `RAS_PREPROCESS_SI_FIXTURE` | `<oracle root>\ebfe-cummins10m\src\Cummins2D.g01.oracle.hdf` | Cummins 10 m | `native_mode_defaults_to_us_conveyance_constant` |
| `RAS_PREPROCESS_CHIPPEWA_701` | a local work folder | Chippewa_2D | `chippewa_701` |
| `RAS_PREPROCESS_TERRAIN_MODS_FIXTURES` | a local work folder | K cases | `terrain_mods` |
| `RAS_PREPROCESS_TERRAIN_MODS_L_FIXTURES` | a local work folder | L cases (7.0.1) | `terrain_mods` |
| `RAS_PREPROCESS_TERRAIN_MODS_V_FIXTURES` | a local work folder | l1bt, l3t | `terrain_mods` |
| `RAS_PREPROCESS_TERRAIN_MODS_O_FIXTURES` | a local work folder | O cases | `terrain_mods` |
| `RAS_PREPROCESS_TERRAIN_MODS_ELLIPSE_FIXTURES` | a local work folder | W cases, l1, l1t (7.0.2) | `terrain_mods` |
| `RAS_PREPROCESS_XS_FIXTURES` | a local work folder | D1 cross-section geometry and plan pairs (7.0.2) | `native_grid`, `native_bitwise`, `native_tables`, `one_d` |
| `RAS_PREPROCESS_MULTIPLE_OPENING_FIXTURE` | `<RAS_PREPROCESS_XS_FIXTURES>/multiple-openings` | 7.0.2 native `beaver.g02.hdf` and `beaver.x02` for `MULTOPEN.g02`, plus `beaver-hw215.g02.hdf` for its 215 ft headwater-limit variant | `native_tables` (tests matching `multiple_opening`) |
| `RAS_PREPROCESS_S2_FIXTURES` | a local work folder | S2 geometries: inline, lidded, pilot and end-walled sections (7.0.2) | `native_bitwise`, `native_tables` (and S2's `storage_s2`) |
| `RAS_PREPROCESS_D4_FIXTURES` | a local work folder | `clc` native 7.0.2 runs at 7 worker limits | `stage2_corrections` |
| `RAS_PREPROCESS_D2_FIXTURE` | a local work folder | ga-full with the two Green-Ampt optional variables blanked | `stage2_corrections` |
| `RAS_PREPROCESS_REGIONS_FIXTURE` | a local work folder | Muncie g04, native 7.0.2 | `regions` |
| `RAS_PREPROCESS_BRIDGE_FIXTURES` | a local work folder | B1 bridge geometry HDFs (7.0.2) | `native_bridge` |
| `RAS_PREPROCESS_ENDMC_VE` | a local work folder | Vermilion | `stitch_order_q` |
| `RAS_PREPROCESS_Q_SAFB` | `<oracle root>\usgs-safb\src\SAFB_RAS2D.g01.L.oracle.hdf` | Scott AFB | `stitch_order_q` |

Fixture tests covered by the shared policy print `FIXTURE_SKIP` when an input is absent. Set `RAS_PREPROCESS_REQUIRE_FIXTURES=1` to turn missing inputs into test failures. Use `--show-output` to see messages on a passing run. Fixture folders carry `MANIFEST.txt` hash lists. Verify archived oracles with `python scripts/oracle.py <hdf> --verify oracles/<id>.json`. Keep `CARGO_TARGET_DIR` and staged models on a local disk. Use `scripts/stage_local.py` for model staging.

### Test index

| Test | Crate | Asserts |
|---|---|---|
| `stage1_native_parity`, `stage1_thread_count_invariance` | stage4 `stage1_parity` | 6 fixtures bitwise in `Faces Profile` and `FacePoints Elevation`, Stage 3 chain bitwise; 1/2/4/8 threads identical |
| `stage3_parity_against_native_701` | core `native_parity` | Stage 3 tables within 1 ulp (observed 0) on the dumps; long faces excluded |
| `long_faces_*`, `threshold_matches_native_smart_for` | core `long_faces` | synthetic long faces against a binary64 serial reference; thread invariance |
| `face_table_analytic` (9 tests) | core | analytic face tables (flat, V-notch, trapezoid, multi-n) and thread invariance |
| `stage4_native_parity`, `stage4_thread_count_invariant` | stage4 `native_parity` | 4 fixtures bitwise in Stage 4 tables; 1 vs 4 threads |
| `stage2_bald_eagle_parity` | terrain `stage2_parity` | 9 fixtures bitwise in every Stage 2 dataset; records `corrected_vs_native` |
| `fast_block_decode_matches_terrio` | terrain `class_raster_fast` | direct decoder equals terrio on every block |
| `chippewa_701` (3 tests) | terrain | layer lookup and polygon priority |
| `all_stages_bald_eagle_bitwise`, `all_sweep_matches_separate_stages`, `native_mode_defaults_to_us_conveyance_constant`, version tests | cli `cli` | end-to-end bitwise; sweep equals separate stages; US constant default; `File Version` handling |
| `upper_guadalupe_stage1_is_bitwise`, `scott_afb_is_bitwise` | cli `residuals_m` | real-model bitwise |
| `vermilion_order_sensitive_stitch_cells_are_bitwise`, `scott_afb_cell_7808_is_bitwise` | stage4 `stitch_order_q` | K(9) order-sensitive cells |
| `terrain_mods` (K, L, O, V, W tests) | cli | controlled cases bitwise (Muncie's 1D components allowed with `--allow-unqualified-component`); V-1 notice; W-1 correction recording |
| `stage2_corrections` (9 tests) | cli | native default bitwise with the D-4 notice; D-4 correction and D-5 share approximation; `--hecras-workers`; the D-4 rule against native 7.0.2 at 4–16 workers; the D-2 correction; `--mode` alias; manifest; be-g01-clcmfn bitwise at 1 and 4 workers |
| `regions` | cli | Muncie g04 `Geometry/Land Cover (Manning's n)` against native 7.0.2 |
| `terrain_modifications` (6 tests) | stage4 | refusal of unsupported forms with the form named |
| `scope` | cli | retained multiple-opening layout and geometry scope check: exit code 3, `refused` record, nothing written, placeholders, plain-text fallback, `--allow-unqualified-component`; each component class on the `fixtures-scope` example geometries (`RAS_PREPROCESS_SCOPE_FIXTURES`); the in-scope oracles not refused |
| `features` unit tests | hdf | structure classification, plain-text record counts, text-file lookup |
| `native` (5 tests), unit tests (3) | structures | weir-map face points on every Bald Eagle connection; exact-or-refused stations; laterals refused; p05 2DBR tables (five bitwise, the US Cells residual pinned); RasGeomPreprocess inventory rules |

### Scripts

| Script | Purpose |
|---|---|
| `scripts/validation_sweep.py` | J sweep driver: `prep`, `oracle`, `rust`; `compare_bundle` |
| `scripts/residuals_m/regress.py` | K/L/J/Scott AFB/Upper Guadalupe regression (`REGRESS_WORK`, `--j`) |
| `scripts/terrain_mods_l/mkcase.py`, `gen_specs.py`, `transplant.py`, `real_oracle.py`, `accept.py` | controlled-case authoring, oracles and acceptance (`MKCASE_ROOT`, `MKCASE_HECRAS_VERSION`) |
| `scripts/endmc_p/fullcmp.py` | every shared dataset against native |
| `scripts/qual_702/qual702.py` | 7.0.2 staging, native runs, native-vs-native comparison |
| `scripts/groundline_v/verify.py`, `scripts/ellipse_w/verify.py`, `scripts/native_default_x/compare.py` | V, W, X verification |
| `scripts/d4_partition/native_workers.py`, `summarize.py`, `cellcmp.py`, `engine_check.py`, `schedule_check.py`, `prep_clc_case.py` | D-4 partition study: native reruns at chosen worker limits, per-cell comparison with candidate partitions, the engine's schedule rule against every run, authoring a Composite LC variant |
| `scripts/regions_r2/native_muncie_p04.py`, `scripts/residuals_r2/t2_native_face_profile.py` | R2 native references: Muncie g04 regions; the ELC face 49594 profile |
| `scripts/residuals_n/native_repeat.py`, `native_diff.py` | native repeat runs and diffs |
| `scripts/ebfe_native.py`, `scripts/ebfe_rust.py` | eBFE native oracles and Rust parity/bench |
| `scripts/stage2_fixtures.py` | Stage 2 fixture authoring (`RAS_STAGE2_FIXTURE_ROOT`, `RAS_STAGE2_FIXTURE_ROOTS`) |
| `scripts/solver_handoff.py`, `scripts/solver_full_rust.py`, `scripts/hdf_writeback.py` | solver runs and guarded write-back |
| `scripts/oracle.py` | capture and verify archived oracles |
| `scripts/structures_2d/build_fixtures.py`, `write_back.py`, `roundtrip.py` | S1 native 7.0.2 references (two runs, compared), structure bundle write-back, strip-regenerate-write round trip |

If you publish results produced with this engine, citing RAS Commander is appreciated; see the [citation guide](https://rascommander.info/ras/cite/).

## P1. Pipe networks

Pipe networks, conduits and nodes are **qualified for HEC-RAS 7.0.2 only** (maintainer rule, 2026-11-30). A geometry with a pipe component must carry the root `File Version` `HEC-RAS 7.0.2 October 2026`. Any other label, 7.0.1 and 6.x included, is refused with reason `pipe-network-file-version`, even with `--allow-unqualified-component`. The pre-7.0.2 drop-inlet and flap-gate attribute layout is also refused. Pump stations are qualified inside a 7.0.2 pipe geometry (2026-12-01, below).

**Rule.** Every pipe dataset is bitwise, or has a documented residual under 1e-6 ft, on every 7.0.2 fixture, across at least two independent networks. Davis and BeaverLake meet it.

**Fixtures.** Both projects were first converted to native 7.0.2 projects through RAS Commander (`scripts/pipe_networks/convert_to_702.py`: `GeomPreprocessor.run_geometry_preprocessor` on HEC-RAS 7.0.2, on local disk I:, from the PR #906 worktree). The plan-compute writer (`Ras.exe`) stamps `HEC-RAS 7.0.2 October 2026` and writes the 7.0.2 attribute layout. On BeaverLake it migrated the legacy drop inlets into the named definition `Top Inlet 1` on 9 nodes, added `DS Gate Type`, wrote `Instantaneous` capitalized and kept the legacy columns after the new ones. Each fixture then starts from a fresh copy of the converted project, forces a mesh rebuild (`Version` `1.0.18`) and runs `RasProcess.compute_geometry` twice on local disk. The fixture root is a local work folder. It holds the inputs, native HDFs, logs, repetition receipts, both terrains and the conversion products and receipts (`conversion/`).

| Fixture (7.0.2) | Native repeatability (2 runs) | Rust regenerated (29 network + 2 terrain profile) | Pipe datasets after write-back | Authored pipe datasets vs. native |
|---|---|---:|---:|---:|
| Davis | 44/44 pipe, 62/62 2D | 31/31 | 44/44 | 13/13 |
| Shape matrix | 44/44, 62/62 | 31/31 | 44/44 | 13/13 |
| Junction shift | 44/44, 62/62 | 31/31 | 44/44 | 13/13 |
| Link reuse | 44/44, 62/62 | 31/31 | 44/44 | 13/13 |
| Culvert opening | 44/44, 62/62 | 31/31 | 44/44 | 13/13 |
| Conduit reroute | 44/44, 62/62 | 30/31: `Cell Polygons Points` 3 rows, M 1 ULP (5.7e-14 ft) | 43/44 (same rows) | 13/13 |
| BeaverLake g01 | 44/44 pipe, 34/34 2D | 31/31 | 44/44 | 13/13 |
| BeaverLake shape variant | 44/44, 34/34 | 31/31 | 44/44 | 13/13 |
| Pipe Arch, Conspan 13/15/17/20 | geometry writer fails twice per fixture | Rust refuses each case, no bundle | — | — |

Write-back preserved every 2D dataset (62/62 Davis, 34/34 BeaverLake), and every input and oracle stayed byte-identical through each Rust command. The node terrain resampling reproduced the stored `Terrain Elevation` on every fixture (0 differences). Two complete comparison runs gave identical parity records. The only field that differed was `unqualified_components_allowed`, because the first run used the build from before qualification. As a second-writer check, the Ras.exe conversion products are bitwise with the engine in all 29 network datasets of both networks.

**Conduit terrain profiles.** 7.0.2 writes both `Terrain Profiles` datasets when it writes a 7.0.2-layout geometry (both writers, every fixture). It drops them only while migrating a pre-7.0.2 attribute layout (Ras.exe conversion of BeaverLake; 4 of 4 local RasProcess runs on the legacy layout). The engine refuses that layout, so it writes the profiles. They are bitwise on all 8 fixtures.

**Top Inlets nondeterminism.** The earlier BeaverLake runs differed in the `Geometry/Pipe Nodes/Top Inlets` group. The cause is the network share, not the geometry. Retained runs on the H: share wrote an empty group (stock, both runs), no group (the first shape trial) or a partial group (`Points Info` and a (0, 0) `Points Points`, no `Attributes`; first shape rerun). Local runs on I: wrote the complete group in every case: `Attributes` (4 definitions), `Points Info` (4) and `Points Points` (9 nodes). That held in 4 of 4 RasProcess runs on the legacy layout, 4 of 4 on the 7.0.2 layout and both Ras.exe conversions. The engine does not regenerate the inlet definitions, which geometry preprocessing does not compute. Write-back preserves the authored group, which equals native 7.0.2 on every fixture. Native runs must stay on local disk.

`conduit-reroute` keeps its known 1-ULP residual in the M coordinate of `Cell Polygons Points` rows 2302, 2303 and 2309 (cell 438, conduit 23, ID 110). It is under the 1e-6 ft tolerance and pinned by `conduit_reroute_residual_is_pinned`.

**Pumps and remaining gaps (2026-12-01).** Seventeen new native 7.0.2 fixtures were built twice each on local disk D:, with RAS Commander, one job at a time (root a local work folder). Thirteen ran through RasProcess `CompleteGeometry`; four (`c-*`) ran through a `Ras.exe` geometry preprocess, which also writes the stage-C `GeomPreprocess` tables. Every successful native case repeated bitwise in all pipe, pump, 2D and `GeomPreprocess` datasets. Two complete comparison rounds over all 30 fixtures gave identical records (P1 status).

| Feature | Fixtures | Result | Status |
|---|---|---|---|
| Pump cell datasets (`Inlet Cells`, `Outlet Cells`) | 8 pump-specific (stale rows, 2D inlet, a three-cell inlet, two stations, BeaverLake) plus every Davis fixture | Bitwise on all; 9/10 to 11/11 pump datasets after write-back equal native, the rest authored | **Qualified** (`pump-stations` in 7.0.2 pipe geometry) |
| Stage-C pump records (`Node Info`, `NODE2ICS`, `IBC_CON`) | 4 `Ras.exe` fixtures | 19/19 datasets and 3/3 attributes bitwise | Verified and reported; not written (`Ras.exe` rewrites them at plan compute) |
| `Weir / Orifice` gates | 3 (one face with offsets, several faces, BeaverLake) | 31/31 regenerated, 44/44 after write-back | Refusal lifted; 7.0.2 completion writes no coefficient |
| Node elevations on terrain modifications | 2 modified (raise a junction; lower an outfall under its crown), 2 stale attributes | 31/31, 44/44 | Polygon modifications accepted. Native builds the mesh from the stored `Node Type` and the volumes from attributes refreshed in memory from the modified terrain, never written back (defect P1-7 as revised by the third pass, `--correct-node-terrain-mods`) |
| Offset self-intersection trimming | `offset-crossing` (native succeeds) | 31/31 regenerated, 44/44 and 10/10 after write-back (75 faces, 74 cells of conduit 95) | **Refusal lifted** (third pass) |
| Sharp-turn fallback (plain offset) | `sharp-turn` (native succeeds) | 31/31, 44/44 and 10/10 (27 faces, 26 cells of conduit 110) | **Refusal lifted** (third pass) |

**Third pass (2026-12-01).** The plain-offset fallback, self-intersection trimming, the stored-`Node Type` mesh rule and the pump rules (NUL-filled `IBC_CON` strings, one end-code rule, no default centerline, the inline-structure refusal, the conditional placeholder reach) (P1 third pass). Two complete comparison rounds over all 30 fixtures with build `0da7111` gave identical records (a local work folder). Every pipe and pump dataset is bitwise on all 25 successful fixtures (Davis 19, BeaverLake 6), except the pinned `conduit-reroute` residual. The third-pass mitre operand order is IEEE-identical to the engine's and does not remove that residual. The five writer-failure fixtures are refused.

**HEC-RAS 7.0.2 on the written-back gap geometries.** Through RAS Commander (PR #920 build), on D:, one job at a time, each `.prj` listing only `p02`, `RasCmdr.compute_plan(force_rerun=True)` ran on `sharp-turn` and `offset-crossing` with the Rust products written back. The written geometries equal native in 54/54 pipe and pump datasets. `Ras.exe` reported "Pipe Network property tables are current" and left them unchanged. `sharp-turn` completed (volume error 0.1291 %). `offset-crossing`'s pipe solution went unstable at conduit 95's downstream node and the run terminated. In both cases a control run on the native fixture geometry produced identical compute messages (timings aside) and 184/184 bitwise output datasets. The instability belongs to the self-crossing test geometry.

**Still refused (open):** ground-line or ellipse modifications under pipe nodes (implemented from the third pass, no native node fixture), pumps with a 2D-area end but no stored centerline and pump inlets on the first cross section below an inline structure (native data errors), and pump stations outside the qualified pipe and [1D-only layouts](#1d-pump-stations-and-legacy-roughness).

**Tests.** `beaverlake_702_matches_native`, `pre_702_pipe_layout_is_refused` (pipes), and `pipe_networks_outside_702_are_refused_even_when_allowed` and `qualified_pipe_networks_run_without_override` (cli `scope`) were added. On 2026-12-01 `pump_cell_datasets_match_native`, `pump_connection_tables_match_native_stage_c`, `weir_orifice_gates_match_native` and `node_elevations_follow_native_terrain_sampling` were added (pipes `native`). The third pass replaced `offset_trimming_and_sharp_turn_fallback_stay_refused` with `offset_trimming_and_sharp_turn_fallback_match_native` and added the unit tests `end_codes_follow_the_one_rule`, `ibc_con_strings_are_nul_filled_to_the_longest_value` and `pump_inlet_below_an_inline_structure_is_refused`. Third-pass strict run (`RAS_PREPROCESS_REQUIRE_FIXTURES=1`, both pipe fixture roots, build `0da7111` plus docs): `cargo test --release --workspace --no-fail-fast` passed **208 tests in 29 test suites, 0 failures, 1 ignored microbenchmark** (log a local work folder); the rewritten parity evidence JSON files were restored. Davis now runs without an override in `qualified_pipe_networks_run_without_override`. Earlier strict run (before the third pass): with `RAS_PREPROCESS_REQUIRE_FIXTURES=1`, the 7.0.2 fixture root and `RAS_PREPROCESS_PIPE_GAP_FIXTURES`, `cargo test --release --workspace --no-fail-fast` passed **205 tests in 29 test suites, 0 failures, 1 ignored microbenchmark** (log a local work folder). The parity evidence JSON files the suite rewrites were restored. Earlier result: Every pipe oracle test asserts the 7.0.2 label of its input. With `RAS_PREPROCESS_REQUIRE_FIXTURES=1` and the 7.0.2 fixture root, `cargo test --release --workspace --no-fail-fast` passed 200 tests in 29 test suites, with 0 failures and 1 ignored microbenchmark. Every pipe oracle test ran. The log is `fixtures-pipes-702/reports/cargo-test-702-strict.log`.

The oracles, comparison procedure and residuals are recorded in P1.

## S1. 2D-structure connectivity tables

`ras-preprocess structures` regenerates the six `2DBR *` tables of 2D bridges (RAS Mapper, geometry completion) and the face-point lists of `Default Weir Connectivity` (Ras.exe, text conversion). It compares them with a completed native 7.0.2 geometry and checks the RasGeomPreprocess structure inventory. Native behaviour comes from the 2026-12-01 2D-structure study and native output (workstream S1).

**Fixtures.** Seven `RasExamples` cases, each run twice geometry-only on HEC-RAS 7.0.2 through RAS Commander on local disk D:, with the `.prj` pruned to the target plan. Both runs are byte-identical in every `Geometry/` dataset.
- BaldEagleCrkMulti2D p01, p03, p04, p05 and p18;
- Muncie p03 and p04.

Retained at a local work folder (`RAS_PREPROCESS_STRUCT_FIXTURES`).

| Case | Structures | 2DBR tables | Weir-map face points | Weir-map stations | Inventory |
|---|---|---|---|---|---|
| bald-p01 (g01) | SA → 2D Dam, 3 levees | — | 4/4 connections identical | refused (weir profiles) | all match |
| bald-p03 (g09) | Sayers Dam | — | 1/1 | refused | all match |
| bald-p04 (g13) | perimeter SA → 2D Dam, 3 levees | — | 4/4 (Dam via the inferred perimeter rule) | refused | all match |
| bald-p05 (g03) | 7 2D bridges, 3 levees, Sayers Dam | Faces 186, Cells 128, DS Cells 81, BU 67, BD 78 bitwise; US Cells 79 rows, 2 differ | 11/11 | 5 bridges without a weir profile bitwise (zero); 6 refused | all match |
| bald-p18 (g11) | two-mesh Dam | — | 1/1 (12 HW, 13 TW) | refused | all match |
| muncie-p03, -p04 | 2 laterals | — | 26 river stations and 132 mesh face points per geometry | all 158 rows bitwise per geometry | not checked |

**Write-back.** On p05 the five qualified tables are identical to native after `structures --out` and `scripts/structures_2d/write_back.py` (`roundtrip.py`): bytes, dtype, shape, maximum shape, chunks, compression and attributes all match, and no other dataset changes.

**Refused.**
- The 2D-bridge family of curves: the 1D bridge engine at `8841aa0` reproduces no whole table.
- Weir-map stations of structures with a centerline weir profile: 13 of 15 straight-line rows are bitwise, curved lines are off by feet.
- Lateral structures outside the stationing cases above.
- Skewed or multi-segment bridges and `Bridge Opening (2D)`: no fixture.

**Residual.** `2DBR US Cells`, Highway 150 Lowe: one zero-length touch row pair is assigned to the neighbouring cell. Its XS3 start lies about 1e-10 ft inside cell 24705 by exact arithmetic, yet native places it in 24703.

`scope::QUALIFIED` is unchanged (S1).

**Tests.** `crates/ras-preprocess-structures/tests/native.rs` (5) and 3 unit tests. With `RAS_PREPROCESS_REQUIRE_FIXTURES=1`, `cargo test --workspace --release` passed 251 tests in 38 test suites, with 0 failures, 1 ignored microbenchmark and no missing fixture. The tracked parity evidence it rewrote was restored.

## 12. 1D cross-section HTAB research

D1 compares cross-section and reach-cell candidates against native HEC-RAS
7.0.2. The experiments extend the evidence record beyond the qualified 2D
stages. See the D1 status for the file paths,
dataset coverage, residuals, and write-back boundary.

| Case | Native pair | Scope | Rust status |
|---|---:|---|---|
| Bridge Hydraulics | 25/25 datasets per HDF bitwise | 57 sections, including bridge approaches and ineffective blocks | Computed, written back, HEC-RAS plan verified; bridge unqualified |
| Bald Eagle Creek, XS variant | 25/25 datasets per HDF bitwise | 178 sections, basic n and levees | **Qualified**: computed, written back, HEC-RAS plan verified |
| Junction Hydraulics | 27/27 datasets per HDF bitwise | 20 sections, three reaches, junction cells | Computed, written back, HEC-RAS plan verified; bridges and culvert unqualified |
| Beaver Creek obstruction variant | 25/25 datasets per HDF bitwise | 57 sections, one controlled blocked obstruction | Computed, written back, HEC-RAS plan verified; bridge unqualified |
| West Fork Calcasieu | 27/27 datasets per HDF bitwise | 1,808 sections, 24 reaches, 10 junctions, 251 sections with permanent blocks | Computed and written back; structures unqualified. The structure-free variant is **qualified**: written back, HEC-RAS plan verified |
| Round-3 constructed | 27/27 datasets bitwise | 14 sections, 2 junctions: faces on a bank and a slice station, end and face levees, abutting blocks | **Qualified** geometry: computed, written back; no plan run |
| Round-4 constructed | 27/27 datasets bitwise | 14 sections, 2 junctions: left levee on a face, zero-width overbank, wet-right-end first-point levees, blank crest, unsorted blocks, run start on a face | **Qualified** geometry: computed, written back; no plan run |
| Round-5 constructed (`proj5`, `proj5c`) | 27/27 datasets bitwise each | 14 sections: levees on faces whose channel-side point is the top, a face start below the mid-height, a zero-width right overbank, a blank crest out of the cell range | **Qualified** geometry: computed; no plan run |
| Inline structures (Overflow g01/g02, Inline_3Gates, three Rule plans, Dam Breaching g03) | 25/25 datasets bitwise (computed elements on the storage-area geometries) | auxiliary `XSEC Info` row per inline weir, split reach cells, effective-minimum `ZMN` | Computed; see [inline qualification](#inline-weirs-and-gated-spillways) |
| HagerLatWeir g02 | 25/25 datasets bitwise | banks on vertical end walls: `.x##` text start, empty overbanks | **Qualified**: computed and written by `all` with its no-tailwater lateral; no plan run |
| Round-6 constructed (`zmn6`, `lid6`) | 27/27 datasets bitwise (`zmn6`); computed elements bitwise (`lid6`) | `ZMN` with blocks over the thalweg, an HTAB start below the bed; closed, partial and touching lids | `zmn6` **qualified** geometry; `lid6` refused (partial and touching lids) |
| Canal g01 | 27/27 datasets bitwise | 66 pilot channels, 2 inline weirs, 32 sections starting left of station 0 | Computed; this geometry also contains 1D bridges |
| Orleans g04 | computed elements bitwise | 284 closed lids; storage areas computed by S2 | Computed; its other components (inline and pump structures) stay unqualified |
| Manning's n Calibration g01 | computed elements bitwise | 6 obstruction layouts refused | Refused (obstructions) |

### 12.1 B1 bridge family of curves

For a retained native 7.0.2 geometry with bridge tables, run
`ras-preprocess bridge-htab <geometry.gNN.hdf> --generate --submerged --brief`.
The command regenerates free-flow and submerged curves from bridge geometry
and reports bitwise matches in the stored flow and headwater rows. It opens
the HDF read-only. This comparison covers curve rows. Qualifying geometry
preprocessing also requires matching the complete structure table layout and
attributes and verifying write-back in HEC-RAS.

The Bridge Hydraulics plan 03 variants each have 50 stored submerged curves
for Beaver Creek, Kentwood 5.4. The repeatability fixtures each use two
Windows 7.0.2 runs with identical structure tables. Their folders contain the
geometry HDF and its `native.json` receipt.

Bridge qualification and solver handoff use Windows HEC-RAS 7.0.2 references.
Native captures require an explicit completion receipt and a generous timeout;
a timed-out capture remains unresolved.
The Wine captures below are retained for historical comparisons.

| Case | Bitwise curves after the submergence fallback | Bitwise curves with the terminal discharge limit |
|---|---:|---:|
| `beaver-slope-1` (Average Conveyance) | 40 | 45 |
| `beaver-slope-2` (Average Friction Slope) | 40 | 42 |
| `beaver-slope-3` (Geometric Mean Friction Slope) | 39 | 41 |
| `beaver-slope-4` (Harmonic Friction Slope) | 35 | 45 |
| `beaver-pressure-weir` | 40 | 45 |
| `beaver-momentum` | 38 | 38 |
| Kentwood with 90% maximum weir submergence (cluster replay) | 40 | 46 |

The pressure-weir solver can reuse the preceding split to seed the first
opening-flow trial when its combined discharge is within 50% of the new
discharge. The 10% step limit on the second trial requires agreement within
20% and an energy bound established by the first trial. A fixture-free test
covers both bounds, the 20% threshold, and an early energy rejection.

When the roadway reaches the authored maximum weir submergence, the
selector keeps the energy solution. Applying the submergence check
increased bitwise stored-curve counts on four of the six Kentwood variants.
[HEC-RAS 7.0 Hydraulic Reference Manual, high-flow computations](https://www.hec.usace.army.mil/confluence/rasdocs/ras1dtechref/7.0/modeling-bridges/hydraulic-computations-through-the-bridge/high-flow-computations).

For tailwaters above the last solved free-flow tailwater, the submerged
grid uses the terminal free-flow discharge as its limit. This includes the
free-flow extension point when present. Both the Average Friction Slope and
90% weir submergence cases retained all 51 bitwise free-flow rows.

The Windows HEC-RAS 7.0.2 Kentwood controls slope both soffits from
215.50 ft to 215.90 ft over 197 ft. One retains the nine authored piers.
The other removes the piers. Native stores 51 free-flow rows and 50
submerged curves in each case. In the pier control, each wall meets the
lower of the local soffit and the authored pier top. That rule
reproduces all 36 pier-edge elevations in the retained native run file
after the eight-character text round trip. The diagnostic integrates
wetted area and perimeter below the straight soffit and counts free
surface width only where the water lies below it. Both sloped Kentwood
controls produce 51 free-flow rows and 50 submerged curves. Each has
two bitwise free-flow rows and zero bitwise submerged curves.

`bridge-htab --generate --submerged` reports `Info` and `Values` separately
for each generated bridge. The `Info` comparison checks the curve lengths
and their contiguous offsets. The `Values` comparison checks the packed
flow and headwater rows in storage order. Supply `--plan <file.p##>` to
check the authored unsteady bridge friction method against the native
table and apply the plan encroachment check.

#### Unsteady 7.0.2 bridge corpus

The 1D bridge cohort contains 15 geometries. The original replay recorded
14 refusals against Windows references. A Windows 7.0.2 capture of
`3Reach_with_Lat.g01` from plan `p01` completes the reference set. Each row
identifies one geometry and its archived unsteady plans. Baxter g02 also
serves a steady plan. Mixed 1D/2D geometries have a separate qualification
lane.

| HEC example | Geometry | Unsteady plans | Baseline refused components |
| --- | --- | --- | --- |
| Balde Eagle Creek | `BaldEagle.g01` | `p01` | Bridges and inline structures |
| Baxter RAS Mapper | `Baxter.g02` | `p02` | Bridges |
| Bridge Hydraulics | `beaver.g01` | `p03` | Bridges |
| Dam Breaching | `BaldEagleDamBrk.g01` | `p04`, `p05`, `p11` | Bridges and inline structures |
| Dam Breaching | `BaldEagleDamBrk.g02` | `p02`, `p03`, `p06`, `p07`, `p09`, `p10` | Bridges and inline structures |
| Dam Breaching | `BaldEagleDamBrk.g03` | `p08` | Bridges and inline structures |
| Example 17 - Unsteady Flow Application | `Diamond.g01` | `p01` | Bridges and culverts |
| Example 22 - Groundwater Interflow | `GroundwaterInterac.g02` | `p02` | Bridges and culverts |
| JunctionHydraulics | `JunctionHydraulics.g01` | `p01` | Bridges and culverts |
| JunctionHydraulics | `JunctionHydraulics.g02` | `p02` | Bridges and culverts |
| Lateral Structure connected to a River Reach | `3Reach_with_Lat.g01` | `p01` | Bridges and culverts |
| Multiple Reaches with Hydraulic Structures | `3ReachUnsteady.g01` | `p01` | Bridges and culverts |
| Rule Operations | `Canal.g01` | `p01` | Bridges and inline structures |
| Simplified Physical Breaching | `BaldEDmbrk.g02` | `p01` | Bridges and inline structures |
| Unsteady Flow Encroachment Analysis | `UnsteadyEncroachment.g01` | `p02`, `p03` | Bridges |

All 23 archived unsteady plans in this cohort select Average Conveyance
for bridges. The Windows geometries contain 63 bridge instances,
counting a bridge once per geometry. The delivered geometry records
include standard step and pressure-weir high-flow modes. The WSPRO-only
Kentwood variant is a separate diagnostic fixture.

| Soffit shape across the two faces | Bridge instances | Examples |
| --- | ---: | --- |
| Rectangular opening with vertical ends | 18 | Kentwood 5.4, Fall River 9.55, Diamond 1.895 |
| Horizontal two-point soffit | 9 | Butte Creek 0.22, Baxter 44367 and 4514, Canal |
| Sloped two-point soffit | 2 | Baxter Upper Reach 77737 and 63211 |
| Sloped soffit with vertical ends | 4 | Bald Eagle Creek 103245 and Lock Haven 103051 |
| Other profiles, including compound soffits and sloped abutments | 30 | Bald Eagle, Baxter 45360 |

Simple sloped soffits occur on six bridges across five stock geometries.
The sloped and compound profile categories together affect 36 bridges
across six geometries. None of the 63 stock bridge instances enables
WSPRO.

The straight-soffit diagnostic generates complete curve families for
Baxter Upper Reach 77737 and 63211 and Baxter Lower Reach 45360. The
bitwise free-flow and submerged counts are 16/51 and 8/50, 13/51 and
5/50, and 38/51 and 18/50, respectively. The other sloped stock cases
contain compound soffits, variable-width piers, levees, or more than
one bridge coefficient record. The diagnostic refuses those inputs.

The `be-bar-103051-deck-only` diagnostic fixture isolates the sloped
soffit with vertical ends on `BaldEagleDamBrk.g08` at Lock Haven RS 103051.
The retained 7.0.2 reference uses a 650.21-to-648.1 ft soffit and was
prepared with the stepped piers and abutments removed. The original
bridge with those features remains refused. The diagnostic reproduces
the transition and low-chord discharges of 320,940.28125 and
294,513.40625 cfs, respectively, and the prescribed 700,000 cfs maximum.
The initial maximum-discharge trial uses an open profile for the
provisional critical-depth guard on this deck-only layout. The face
property tables and the real critical-depth record use the roof profile.

| RS 103051 comparison | 7.0.2 parity |
| --- | --- |
| Cold replay at native flows | 42/49 raw solved headwaters bitwise. The largest raw difference is 0.299255 ft at the dip. Applying the table's dip cleanup reduces the maximum difference to 0.003113 ft. |
| Generated free flow, including the zero and extension rows | 51/51 discharges and 46/51 headwaters bitwise. The five remaining headwaters differ by one binary32 step (0.000061 ft). |
| Stored submerged curves | 34/50 curves bitwise. Curves 32–38 differ in row count, and nine curves differ at equal row count. |
| Packed `Info` | 32/51 rows bitwise. |
| Packed `Values` | 862 generated rows and 884 native rows. |

The generated curve carries the range search's standard-step state into
the low-flow solves. Starting the native-discharge replay after the range
search reproduces the first two native headwaters. At the first discharge
the downstream stage is the same in the cold and range-seeded runs, and
the carried initial trials change the face stages and upstream headwater.
Reusing the start-of-call critical record for the unbroken upstream face
changes the trial sequence at solved point 4. Its upstream face stage
changes from 617.606079 to 617.610291 ft, and its headwater reaches the
native 620.041992 ft in both replays. Seven more submerged curves match
bitwise after this change.
The generated curve also flattens the dip at solved point 47. The preceding
headwater still differs by one binary32 step, so both stored points retain
that difference.

In the submerged family, Rust first reports a meeting at 553,394.6875 cfs
on curve 33 and takes no further hydraulic samples on that curve. The
native table retains later grid knots at about 590,316 and 627,211 cfs.
Curves 34–37 also end earlier in Rust. The curve separation pass propagates
differences from preceding curves. On curve 32, the native headwater at
479,631.59375 cfs is 0.01 ft above curve 31's headwater at the same flow.
Rust's curve 31 is 0.075867 ft lower there, and curve 32 has no inserted
separation knot at that crossing. The five generated free-flow headwater
differences and the earlier submerged meetings remain unresolved.

All ten Simplified Physical Breaching bridges have four coefficient
records per bridge, with differing method settings. The diagnostic
stops at coefficient selection for those bridges.

For a horizontal two-point soffit, the diagnostic clips the approach
ground to the part of the opening below the soffit and applies the
pier geometry inside that interval. Multiple ground openings and
piers ending below the soffit still require separate treatment.
Windows HEC-RAS 7.0.2 comparisons give 40 of 51 bitwise free-flow rows
and 10 of 50 bitwise submerged curves for Baxter Lower Reach 44367.
Diamond South 1.895 uses the standard-step energy grade for the low
chord bracket. The predicted low-flow limit is 3,357.6240234375 cfs
against 3,357.6279296875 cfs in Windows, and six submerged curves
match bitwise.
The roadway crest keeps ground vertices at deck crossings, including
the 220 ft contact at Butte Creek 0.22. The automatic discharge search
reproduces the initial trial's discharge and headwater and the maximum
discharge of 7,824.9619140625 cfs. When the downstream bridge face
controls at critical depth, the momentum profile marches from that face
to the upstream approach. The momentum solve switches between
interpolation and bisection using the current force residual and
continues refining after a near balance. On Butte Creek the pressure
transition is 622.64453125 cfs against 622.961669921875 cfs in Windows
7.0.2. Using the provisional Yarnell stage for the upper low-flow
bracket gives 302.80322265625 cfs against 302.799072265625 cfs in Windows.
The diagnostic generates 50 free-flow rows with one bitwise match.
All 50 stored submerged curves differ.

At the 1,814 cfs pressure bracket trial, the downstream section has
two critical-depth candidates. Starting from the lower-energy candidate
at 82.667 ft gives a pressure transition of 622.9634399414062 cfs.
The low-flow limit in the same experiment moves to 295.1199951171875 cfs.
The bridge remains outside the qualified scope.

Both Canal bridges have horizontal soffits and pier caps that widen
from 1.5 ft to 3 ft. The diagnostic constructs the stem as part of
the ground profile and the widening cap as part of the soffit. The
four faces reproduce 418 ground vertices and 288 soffit vertices
bitwise against the retained Windows run file. Both bridges use
standard step throughout, so the diagnostic skips the pressure
transition and low-chord discharge searches. The first positive
free-flow discharges are within 0.0023 cfs of Windows. Each bridge
reproduces one of 51 free-flow rows bitwise. All 50 submerged curves
still differ on each bridge.

Baxter Lower Reach 44367 has computed ground elevations at three
authored soffit-end stations. Applying the same eight-character
round trip used for pier-edge elevations reproduces all 145
face vertices in the retained run file. Butte Creek 0.22 reproduces
all 16 face vertices. Both bridges still differ in stored curves.

A blank sluice discharge coefficient uses the upstream water-surface
depth divided by the hydraulic depth of the opening. The submerged grid
starts with the downstream bed at zero discharge. When a first pass
reaches the headwater limit, its terminal discharge bounds the next
tailwater grid, and the current grid remains eligible for refinement.
All five stock occurrences of Fall River 9.55 reproduce the packed
`Info` and `Values` datasets, including all 51 free-flow rows and all
50 submerged curves. Once tailwater reaches the downstream high chord,
the weir submergence correction uses energy interpolated from the
receiving approach table. The face selection and initial pressure
search still use the exact downstream energy. When pressure energy is
below both energies at an ineffective-flow break, the stage search uses
the real section and limits the search to the pressure energy. The
pressure-weir calculation remains eligible at the configured maximum
weir submergence. The standard-step switch applies above that limit.
[HEC-RAS 7.0 User's Manual, bridge data](https://www.hec.usace.army.mil/confluence/rasdocs/rasum/7.0/entering-and-editing-geometric-data/bridges-and-culverts/entering-and-editing-bridge-data).
[HEC-RAS Hydraulic Reference Manual, pressure flow](https://www.hec.usace.army.mil/confluence/rasdocs/ras1dtechref/7.0/modeling-bridges/hydraulic-computations-through-the-bridge/high-flow-computations).

Kentwood 5.4 reproduces all 51 free-flow rows and all 50 stored submerged
curves in the stock geometry and both controls. On the retained 7.0.2
Kentwood Average Conveyance, pressure-weir, and Average Friction Slope
fixtures, the generated free-flow rows, submerged curves, and packed `Info`
and `Values` datasets are bitwise equal to native 7.0.2; rejecting upper
break-interval copy solutions at or below the real-section critical water
surface closes the 1-ULP residual on curve 42 row 1 of Average Friction
Slope and raises `beaver-momentum` from 38 to 46 of 50 bitwise submerged
curves. Read-only cross-section and connectivity comparisons are bitwise on
all 64 evaluated datasets across these three Kentwood geometries.

#### Flat-soffit bridge preprocessing

`all` supports one bridge on one unsteady 1D reach in US customary units
with Windows 7.0.2 reference coverage. The qualified layout uses matching
rectangular openings, a level broad-crested roadway, standard-step low
flow, pressure-weir high flow, specified pressure coefficients, and
Average Conveyance bridge friction. It uses the standard 50 free-flow
points, 50 submerged curves, and 20 points per submerged curve as its
authored requests. The bridge guard checks the geometry and plan inputs.

```text
ras-preprocess all model.g01.hdf --plan model.p03 --out bundle
python scripts/xs_tables/write_back.py model.g01.hdf bundle/1d output.g01.hdf
```

The plan defaults to the unique sibling unsteady plan that references
the geometry. The 1D bundle includes the cross-section and connectivity
products alongside the bridge `Info` and `Values` arrays. The Python
writer creates the complete rating family in a new HDF. Use the
`bridge-htab` diagnostic to compare supported curve families to native
data.

The production bundle and writer regenerated both Kentwood controls
from renamed copies after removing their bridge rating-table groups.
Both regenerated files match Windows 7.0.2 across 104 unique geometry
datasets and 101 attribute paths. Four additional paths are hard links
to regenerated cross-section tables. Paired plan 03 solver runs with
retained geometry tables match all 111 non-diagnostic result datasets.

Other bridge layouts still require native preprocessing. HEC-RAS 6.6
and 6.4.1 bridge equivalence remains unverified.

Plan encroachment guards refuse active unsteady encroachment plans
(`Unsteady Encroach Base Plan File=` / `Unsteady Encroach RS=`, such as
`UnsteadyEncroachment p03`) at `1d-plan-geometry-refused`, and refuse
active steady `Encroach Param` values or method-1 `Encroach Node=`
records at `1d-bridges-refused`. Disabled base-plan placeholders
(`Encroach Param=-1` with non-method-1 `Encroach Node=` rows, as in
`UnsteadyEncroachment p02`, native `.g01.hdf` SHA-256 `a59cdf6e`) clear
the encroachment guard; `UnsteadyEncroachment p02` remains refused on
the production path at `validate_flat_bridge_records` for its
unsupported bridge settings (`Use EG for Pressure Criteria`,
`Use Momentum`, `Use Yarnell`), so no previously refused stock model is
newly admitted to production.

The free-flow discharge grid follows the native generator rules on 59 of
63 native structure tables (Beaver, Bald Eagle, Junction, West Fork;
bridges and culverts; 50- and 100-point requests), given Qlow, Qt and
Qmax from the native table.

### 12.2 C1 culvert family of curves

`culvert-htab --generate` regenerates the free-flow and submerged rating
curves from a HEC-RAS 7.0.2 geometry HDF. By default it reads the paired
plan run file (`.x##`). Pass `--plan Project.p01` to build the internal
sections from the authored plan and its referenced geometry. It compares
the complete `Info` and `Values` arrays against the native HDF. A curve
count compares each curve's rows separately.
A row count compares the same storage positions, so a different curve length
can shift subsequent rows.

The comparisons use retained 7.0.2 fixtures in US customary units.
Culvert Hydraulics includes roadway overtopping. The authored-maximum
variants set the maximum headwater to 215.5 ft and constrain the discharge
so the curves stay below the roadway.

| Geometry (plan 01) | Bitwise curves | Bitwise `Values` rows |
| --- | ---: | ---: |
| Culvert Hydraulics `Beav_Culvert.g01` | 51/51 | 811/811 |
| Authored maximum, original barrels | 51/51 | 777/777 |
| Authored maximum, box | 51/51 | 609/609 |
| Authored maximum, circular | 51/51 | 563/563 |
| Authored maximum, ellipse | 51/51 | 625/625 |
| Authored maximum, semicircle | 51/51 | 622/622 |
| Authored maximum, arch | 51/51 | 671/671 |
| Junction Hydraulics `JunctionHydraulics.g01` culvert | 49/51 | 830/832 |
| Example 4 `MULTCULV.g01` with an unsteady plan | 51/51 | 852/852 |
| West Fork Calcasieu `WF_WestForkCalcasieu.g01`, 24 culverts | 917/1,464 | 24,453/40,848 |

Multiple Culverts' submerged curve 25 now matches all rows, using
one-based numbering for the 50 submerged curves. A descending direct
step from above the circular barrel's maximum-conveyance depth uses the
magnitude of the first upstream distance. The change reproduces the headwater
of 32.009624 ft at about 597.51 cubic feet per second and 30.90 ft tailwater.
It also reproduces one previously differing headwater on Fall River
curve 20. Junction Hydraulics matches the free-flow curve and 48 submerged
curves. At 4,558.54 ft³/s, the receiving critical
record supplies the lower bracket across the ineffective-flow crest.
Two stored rows still differ: 531 (4,522.0103 ft³/s at 82.28 ft tailwater)
and 757 (7,709.181 ft³/s at 87.98 ft). Both are two-group
culvert/roadway balances. Each Rust headwater is one binary32 step above
native, and the discharge matches. The approach stage step maps the
upstream energy one step below the accepted Rust energy to the native
headwater at both rows. The residual is therefore in the balance energy.
No offline variant of the group-mean arithmetic, the weir summation
order, or a one-step shift of the receiving boundary reproduces both
rows. A native trace of these two balances is required.
The Fall River barrel layout (an 8 ft circular barrel and two 8 ft box
barrels on the critical-head inlet form) is not one of the qualified
authored layouts, so production admission refuses it independently of its
bridges. The residual affects no retained fixture of an admitted layout:
Culvert Hydraulics, Multiple Culverts and the authored maxima match every
row. Admission over other two-group geometries remains evidence-bound to
those fixtures. The regression test
`authored_scope_refuses_the_fall_river_layout` pins both outcomes.
West Fork's complete families at river stations 33764 (Brushy Branch)
and 227087 (Hickory Branch) match both arrays.

The authored path reads bank stations, Manning's n changes, and
ineffective-flow areas from the approach sections in
`Geometry/Cross Sections`. It reads the two deck profiles from the
`.g##` file. Culvert Hydraulics' deck points at stations 450 and 647 ft
appear in the authored geometry and in the compiled internal profiles.
The HDF's `Geometry/Structures/Profile Data` omits these collinear points.
The selected `.p##` supplies the weir submergence exponent
(`UNET WFX`, default 1 when absent). The reconstructed station-elevation
profiles, bank stations, roughness and ineffective-flow areas matched the
run files on all 54 internal sections in the four stock geometries above.
Both input paths generated identical arrays for all 33 families across
the four stock geometries and six authored-maximum variants.

### Unsteady 7.0.2 corpus refusals

Eight unsteady geometries originally reported the `culverts` refusal.
The curve counts below cover the inline culvert family. Six geometries
also have independent bridge refusals. Production admission clears
Beaver and BeaverSALeak, for a total of **2 of 8**. The separate Multiple
Culverts unsteady example also passes production admission.

| Geometry | Bitwise culvert curves | Additional bridges |
| --- | ---: | ---: |
| `Beav_Culvert.g01` | 51/51 | 0 |
| `Diamond.g01` | 51/51 | 1 |
| `BeaverSALeak.g01` | 51/51 | 0 |
| `GroundwaterInterac.g02`, plan 02 with legacy bridge conversion disabled | 41/51 | 2 |
| `JunctionHydraulics.g01` | 49/51 | 2 |
| `JunctionHydraulics.g02` | 41/51 | 2 |
| `3Reach_with_Lat.g01` | 41/51 | 2 |
| `3ReachUnsteady.g01` | 49/51 | 2 |

The five Fall River crossings have identical native `Values` arrays. Each
has an 8 ft circular barrel and two box barrels with 8 ft rise and 6 ft
span. The 2026-12-08 run-file comparison of `JunctionHydraulics.g01` and
`3ReachUnsteady.g01` differs in the same two rows (531 and 757). The
other three geometries have no retained run file and keep their earlier
count, 11 rows across ten submerged curves. Diamond has a single 6 ft circular barrel and a 20 ft authored
headwater maximum. The upper-range search accepts the 20.507978 ft
approach stage at 645.48065 ft³/s with a 0.51 ft tolerance. That trial
reproduces the native discharge grid, and both culvert arrays match
Windows HEC-RAS 7.0.2 bitwise. The culvert guard remains active for this
geometry pending solver handoff validation.

Beaver and BeaverSALeak each have six box barrels. Beaver's barrels are
6 ft high and 40 ft long with Manning's n of 0.013. BeaverSALeak's are
10 ft high and 90 ft long with Manning's n of 0.030. Both specify a 220 ft
HTAB maximum headwater. The roadway crests are 216.93 ft and 215 ft.
BeaverSALeak has vertical faces at both banks of its approach section.
Checking the reusable critical depth with ineffective areas released
reproduces the two free-flow stages at 43,311.40 and 48,851.83 cubic feet
per second and the three stages on submerged curves 36 through 38. The
free-flow curve matches Windows bitwise. On submerged curve 49, the
preceding stage cutoff supplies a discharge above the free-flow limit.
Curve 50 returns to that limit because curve 49 ends below the maximum
headwater. When curves 48 and 49 end above both limits, extending the
last in-range segment to the free-flow discharge limit reproduces their
packed endpoints. Curve 50 keeps its computed point at that discharge.
Both BeaverSALeak arrays match Windows bitwise on both input routes.

Windows HEC-RAS 7.0.2 supplies the reference for culvert rating tables
and solver handoff. Retained Linux Wine captures support cross-runtime
comparisons. The Windows
and Wine `Info` and `Values` arrays match bitwise on Multiple Culverts,
Beaver, the authored-maximum arch, Diamond, BeaverSALeak, normalized
GroundwaterInterac, Junction Hydraulics `g01` and `g02`,
`3Reach_with_Lat.g01`, and `3ReachUnsteady.g01`.

The Beaver geometry matches all 104 Windows datasets after the dedicated
1D and culvert writers apply 25 cross-section, 39 connectivity, and two
culvert datasets. The other 38 datasets are preserved from the staged
geometry. Dataset layouts and attributes on 126 HDF objects match.
The BeaverSALeak write-back likewise matches all 110 datasets, including
68 regenerated datasets, and the attributes on all 134 HDF objects.
Both combined write-backs used validation overrides, and the resulting
files have different SHA-256 digests from their goldens.

The Windows Beaver handoff used the Rust-generated `Info` and `Values`
with the existing internal boundary tables enabled. Both rating arrays
were preserved. All 51 unsteady result datasets matched the Windows
native solve bitwise, and the run passed volume validation. Three of 220
plan HDF datasets differed, all in the compute summary.

The nine Windows and Wine paired solves match all 650 datasets under
`Results/Unsteady`. The independent Windows-only BeaverSALeak pair then
compared native geometry preprocessing against Rust geometry write-back
with existing internal boundary tables enabled. All 118 unsteady
result datasets match bitwise. Both solves report exactly 4.641938%
volume error against the 1% volume validation limit, with matching
volume terms. The 110 geometry datasets and all HDF object attributes
are identical before and after solver reuse.

Authored GroundwaterInterac plan 02 timed out in both runtimes before
producing a fresh geometry. The controlled plan copy disables the legacy
bridge conversion option and preserves the authored geometry bytes. The
Windows solve for this copy passed volume validation and reproduced the
retained Wine rating arrays bitwise.

The separate Multiple Culverts unsteady example matches all 103 full
geometry datasets and the attributes on 125 HDF objects. Its paired
Windows 7.0.2 solver runs retain all 51 unsteady datasets bitwise. Both
runs passed unsteady volume validation.

Production admission uses the HEC-RAS 7.0.2 US-customary geometry label,
a single 1D reach, an authored unsteady plan and one culvert with an
unskewed broad-crested weir. The qualified group options are one box
(chart 8 scale 1) or an ordered box (chart 10 scale 2) and circular pipe
(chart 1 scale 1). The barrel groups use uniform roughness, unblocked
openings, unit exit loss and the energy method. User rating curves,
connectivity overrides, bridges and other unqualified siblings still
trigger refusals. Supply the sibling `.p##` with `--plan` when multiple
unsteady plans reference the geometry.

`all --out` computes the rating arrays from authored inputs and writes
them to the `culverts` bundle. Apply the `1d` bundle with
`scripts/xs_tables/write_back.py` and the `culverts` bundle with
`scripts/xs_tables/structure_write_back.py`. The structure writer can
create the rating group and its attributes. All three qualified examples
were renamed, had their text geometry modified and their entire culvert
rating group removed, and rebuilt all the same datasets and attributes.
The input directories contained no compiled `.x##` file.

The in-place `write-back-1d` utility updates existing, shape-compatible
datasets on a staged project copy and verifies the written payload
(including qualified 1D culvert and storage-area connection rating
families under `Geometry/Structures/Property Tables/` and matching
native `+inf` surface-area entries in column 2 of
`Geometry/Cross Sections/Property Tables/Cell Value` strictly on
reach-cell terminal rows `start + count - 1` from `Cell Info`). Targets
assembled by `build-hdf` carry the root provenance attribute
`ras-commander Producer = "ras-preprocess build-hdf"` and are refused by
`write-back-1d` and `scripts/xs_tables/write_back.py` so cold-chain
outputs cannot mask stale non-finite values. Against retained
Windows 7.0.2 native geometries, `write-back-1d` passed with
`exact_readback: true`, zero changed dataset digests, and zero full-HDF
differences on `Beaver_LS_SAConn.g01.hdf` (32/119 written),
`Manning'snCalibra.g01.hdf` (70/161 written), `PumpRule.g01.hdf`
(29/110 written), `OrleansEx.g04.hdf` (34/133 written),
`Beav_Culvert.g01.hdf` (31/108 written), `Ungaged_area.g02.hdf`
(`p02` 29/94 and `p03` 29/82 written), and `TU05` (29/107 written).
Use the bundle writers to materialize missing rating datasets. The six
other corpus cases refuse with exit code 3 and `wrote: false` before
any bundle is created.

`culvert-htab --generate --out` continues to provide a validation bundle
with the explicit `--allow-unqualified-component culverts` override.
It writes only the families that match both native arrays bitwise.
HEC-RAS 6.6 and 6.4.1 culvert HTAB equivalence is unverified.

The native comparison suite is opt-in. Set
`RAS_PREPROCESS_REQUIRE_FIXTURES=1`, `RAS_PREPROCESS_C1_FIXTURES`,
`RAS_PREPROCESS_C1_RUN_FILES`, and `RAS_PREPROCESS_XS_FIXTURES` for
`cargo test --locked -p ras-commander-fast-preprocess-xs --test native_culvert`.
Per-PR CI runs the fixture-free tests, including the upper-range bracket,
group history ties, free-flow cuts, thinning, and roadway profile points.

## 13. 1D storage areas, structures and solver connectivity (workstream S2)

See the S2 status for the rules, fixtures,
refusals and questions; the evidence-only S1 note
is superseded. Each fixture is the first of two byte-identical native HEC-RAS 7.0.2
geometry-preprocessing runs of a stock example (a local work folder).

| Component | Computed datasets | Evidence | Engine status |
|---|---|---|---|
| Storage areas | `Polygon Area`; `NSAC`, `NSACON`; area rows of `Skyline` | Bitwise on all 56 areas of 11 S2 fixtures: reaches starting (Dam Breaching g03) and ending (Diamond) at areas, areas reached only by connections, an unreferenced area (Manning's n Calibration); curves copied | **Qualified** in a 1D-only 7.0.2 geometry with cross sections; LatMultXS and Levee Breaching written and computed by HEC-RAS 7.0.2 |
| Lateral structures | `Node Info`, `NODE2ICS`, `IBC_CON` (`LA`, `LS`), `Skyline` couplings | Bitwise: 64 laterals in 13 S2 fixtures (57 to storage areas, one to a reach, six without tailwater): weir, gated, with culverts, breaching | **Qualified** in the same scope |
| SA/SA connections | Nodes, `IBC_CON` (`SP`/8, `WR`/9), area-row couplings | Bitwise: 16 `SP` connections in 4 fixtures (Linear Routing, weirs, a gated one) and 21 family connections in 3 (Beaver, Diamond, Manning's n Calibration) | **Qualified** for unrated connections and the [single box-culvert rating family](#storage-to-storage-box-culvert-rating-family) |
| Inline structures | Nodes, `IBC_CON` (`SP`/2) | Connectivity bitwise: 12 inline structures in 10 fixtures; the auxiliary inline HTAB rows and split reach cells are bitwise since D1 round 5 | Weirs and gated spillways are qualified in the 1D-only 7.0.2 scope. [Inline qualification](#inline-weirs-and-gated-spillways) |
| Bridges, culverts | Nodes, `IBC_CON` (`BR`, `CV`), `NODE2NRC` | Connectivity bitwise on Diamond, 3Reach_with_Lat, BeaverSALeak, Dam Breaching, West Fork and the D1 fixtures | Unqualified (rating families: bridge and culvert workstreams) |
| Pump stations | Nodes, `IBC_CON` (`PD`) | Compiled 1D connectivity bitwise on Pumping Station, Pumping Station with Rules, PumpRule and Orleans | [Qualified 1D endpoint layouts](#1d-pump-stations-and-legacy-roughness) and [qualified pipe layouts](#p1-pipe-networks) |
| River reaches and junctions | `Reach Connections`, `Skyline`, `NODE2ICS` | Bitwise on all 26 fixtures (West Fork: 24 reaches, 10 junctions) | Computed with the D1 bundle; the target's native connectivity is no longer required |

### 1D pump stations and legacy roughness

The 7.0.2 1D bundle includes pump nodes and the `PD` internal-boundary record for one pump station with a cross-section outlet. The inlet can be a storage area or another cross section on the same reach. The engine uses the authored pump curves, attributes and rules. Reach-cell grids start at the lowest surveyed endpoint elevation, including ground isolated by a levee. A profile ending at a levee uses a terminating waterline intersection.

The four geometry references were captured with native Windows HEC-RAS 7.0.2.

| Native unsteady geometry | Generated datasets matching bitwise |
|---|---:|
| Pumping Station `Pumps.g01` | 67/67 |
| Pumping Station with Rules `Pumps.g01` | 67/67 |
| Pumping Station with Rules `PumpRule.g01` | 65/65 |
| Example 23 - Urban Modeling `OrleansEx.g04` | 69/69 |
| Mixed Flow Regime `MixedFlow.g01` | 51/51 |

Independent Wine captures agreed with all Windows geometry datasets for the two Pumping Station fixtures and Mixed Flow Regime. The HDF files have different checksums.

RAS Commander ran the Windows 7.0.2 unsteady solver on native and Rust-written precompiled plans.
The unsteady results and generated geometry carried into those results matched bitwise.

| Fixture | Unsteady result datasets | Generated geometry datasets |
|---|---:|---:|
| Pumping Station | 91/91 | 67/67 |
| Pumping Station with Rules `PumpRule.p03` | 61/61 | 65/65 |
| Example 23 - Urban Modeling | 505/505 | 69/69 |
| Mixed Flow Regime | 48/48 | 51/51 |

The legacy horizontal Manning table in Mixed Flow Regime uses zero placeholders before the valid roughness at the first ground station and after the last active interval. The reader drops these unused rows while preserving validation of roughness on active intervals.

PumpRule `g01` qualifies the case where the crest and ground share an end station and the crest crosses a two-point end face. The auxiliary profile keeps the outer ground vertex and clips the inner vertex to the crest. Interior faces crossing the crest still require native preprocessing.

### Storage-to-storage box culvert rating family

The 7.0.2 US-customary 1D scope admits one SA/SA rating family with a level single box barrel, uniform roughness, and a level broad-crested overflow weir. The qualified table uses 50 free-flow rows and 50 submerged curves with 20 requested rows per curve. The compiler brackets the culvert discharge at each pair of stages and alternates linear interpolation and bisection using a 0.001 ft headwater tolerance. Overflow is evaluated at the same stages and added to the barrel discharge. Use the all command with a bundle output and the 1D bundle writer to create the rating datasets and attributes.

The Windows HEC-RAS 7.0.2 Storage Area Hydraulic Connection example (`Beaver_LS_SAConn` g01, plan p01) matched all 51 packed `Info` rows and 714 `Values` rows for `Clv Bayou-Ramden`. Write-back matched all 115 geometry datasets and all 114 geometry attributes. Paired Windows 7.0.2 precompiled solver runs on win702-a matched all 100 `Results/Unsteady` datasets and all 115 solver-output geometry datasets.

### Storage-connection and internal 2D bridge rating families

The `structures` report checks the native `Geometry/Structures/Property Tables` subgroup names
and the `NRCF` count against the input geometry's structure attributes. Native HEC-RAS 7.0.2
assigns a family named for the connection to `Weir/Gate/Culverts` SA/SA connections with
`Use RC Family` set. The retained S2 cases contain 18 culvert-free families in Manning's n
Calibration and three families with culverts in Diamond and Beaver. The `WR`/9 solver
connectivity is covered by S2. The native `Info` and `Values` arrays still require native
preprocessing.

Bald Eagle g03 contains seven internal 2D bridges. Their six `2DBR *` connectivity tables are
bitwise ([S1](#s1-2d-structure-connectivity-tables)). Each bridge also has a native
`<area>, <bridge>` family. Curve generation for those bridges and bridge openings with a
storage-area endpoint remains unqualified.

Native HEC-RAS 7.0.2 Bald Eagle g12 (p19) uses the same `LA`/3 solver node and writes no
rating-family group when the single storage-to-2D weir has the family flag, a single box culvert,
or both. The three variants have no 1D river reaches or lateral structures. All 13 weir rows
are bitwise, and the culvert variants change the structure attributes and add five culvert-group
datasets. The test culvert is a single 20 ft by 6 ft box with a 100 ft barrel and both ends at
station 3100 ft. The engine checks the retained solver node, empty rating-family inventory, and default weir connectivity
table. For a culvert it also regenerates and compares the two barrel endpoints bitwise, together
with the centerline indexing. This case requires matched headwater and tailwater barrel stations,
a native default centerline, and a single barrel in a single box culvert group. Write-back
preserves the native connection products and updates the computed 2D tables and storage polygon
area. Other mixed connections with the family flag or culverts still require native preprocessing.

The default barrel also compares bitwise on the combined g12 variant in native 6.6 and 6.4.1.
Both versions use an earlier structure layout without `Default Weir Connectivity`.
The write-back qualification requires the 7.0.2 layout and version label.

### 13.1 Provisional stock 1D examples on HEC-RAS 7.0.2 under Wine

The 1D runtime check compared CulvertFlap g01 with independent Windows HEC-RAS
7.0.2 and matched 105 of 105 geometry datasets. Six datasets differed from
Windows for 2D Bald Eagle g11, and one differed for mixed Muncie g04. The Wine
results in this section are provisional. Windows HEC-RAS 7.0.2 supplies the
reference for release comparisons.

RAS Commander rebuilt the geometry HDFs from the 7.0 example archive under
Wine using image SHA-256
`2209d103cbbd3f3d26ca43ead51a668b8c7b21072e049761344227ee88ed3575`.
Jobs `82490` and `82494` supplied 12 fresh 1D HDFs for the provisional check
at Rust commit `93bf5bf`. The Wine checks are outside the corpus comparison
and refusal counts. [Historical input, HDF and dataset hashes](evidence/stock-1d-702-wine.json).

A separate steady-plan pilot (Critical Creek g01, job `82521`) regenerated
the geometry HDF. It contained none of the 51 emitted dataset paths, and the
plan HDF contained seven. Steady-only geometries are outside the unsteady
release scope.

### 13.2 Stock 1D examples on Windows HEC-RAS 7.0.2

RAS Commander rebuilt twelve geometries from the 7.0 example archive on win702-a.
Each capture used the same authored geometry and plan as its earlier Wine run.
The Rust CLI at `102ecdd77651bd70f19950342242706ad0a78e89` used the strict
`all --compare --out` path. Nine geometries matched all 568 emitted datasets.
The scope guards refused three geometries before writing a bundle.
[Windows and Wine comparison hashes](evidence/stock-1d-702-windows.json).

| Stock geometry from archive 7.0 | Plan | Rust versus Windows HEC-RAS 7.0.2 |
|---|---|---|
| Internal Stage and Flow Boundary Condition, IBStageFlowTest g01 | p01 | Bitwise, 64/64 |
| Inline Structure with Gated Spillways, Inline_3Gates g01 | p01 | Bitwise, 64/64 |
| Lateral Strcuture with Gates, TwoGateGrps g01 | p01 | Bitwise, 66/66 |
| Lateral Structure connected to a River Reach, 3Reach_with_Lat g01 | p01 | Refused bridges and culverts |
| Mixed Flow Regime, MixedFlow g01 | p02 | Refused invalid cross-section Manning's n stations or values |
| Storage Area Hydraulic Connection, Beaver_LS_SAConn g01 | p01 | Refused the Clv Bayou-Ramden connection rating family |
| Example 19, ModPulsRoutingTes g03 | p06 | Bitwise, 51/51 |
| Example 21, Overflow g01 | p01 | Bitwise, 64/64 |
| Example 21, Overflow g02 | p02 | Bitwise, 64/64 |
| Example 21, Overflow g03 | p05 | Bitwise, 67/67 |
| Example 21, Overflow g04 | p06 | Bitwise, 64/64 |
| Example 21, Overflow g05 | p07 | Bitwise, 64/64 |

All twelve native HDF file hashes differ between Windows and Wine. All 66
retained dataset hashes for TwoGateGrps g01 and all 51 for ModPulsRoutingTes g03
match the Windows captures. The other ten Wine receipts have whole-file hashes
only, so their dataset parity is unknown.

### 13.3 Windows example corpus replay on current main

At Rust commit `0ab5254d0ae7b4b0d2bad7477364d88f24ca0f0e`, 52 of 69
Windows HEC-RAS 7.0.2 geometries matched all 3,123 emitted datasets. The
other 17 triggered the production scope guard, returned exit code 3, and
reported `wrote: false`. All 17 cite a 1D bridge guard, including three mixed
1D/2D cases. Six of the 17 also cite a culvert guard. The replay launched no
native processes. It used 44 original Windows HDFs, 12 alternate retained
Windows HDFs, and 13 same-plan Windows recaptures. The evidence includes
the release binary SHA-256, replay receipt SHA-256, and the HDF and
dataset hashes used for each row.
[Windows corpus ledger](evidence/stock-702-windows-ledger.md) ·
[Archive-specific evidence](evidence/stock-702-windows-main.json).

Since the 48-bitwise checkpoint, the Advanced Inline Structure example
(`InlineStructureE.g01`) matched 66/66 datasets. Both NavigationDam geometries
(`ROCK_TEST.g02` and `StPaul.g02`) matched 64/64 each. The Manning's n
Calibration example (`Manning'snCalibra.g01`) matched 105/105.
Muncie g02 and g04 remain bitwise at 78/78 and 86/86, respectively.
Bald Eagle g06, g08 and g10 remain refused under the mixed river and bridge
scope guard.

Six cases are outside the 69 comparisons. The original HDFs for four
earlier witnesses were unavailable for re-verification. JunctionHydraulics
g04/p03 and Multiple Reaches with Hydraulic Structures g02/p02 initially
timed out with the task override `max_wait=190` seconds in
`GeomPreprocessor.run_geometry_preprocessor`. The follow-up ticket
`5000-20261206T2329599840702Z-25cc071cd7fd` allowed up to 10,800 seconds
per model. Both archived plans specify `UNET Convert EG Bridges= 1`.

**JunctionHydraulics g04/p03** was stopped without observed progress.
`Ras.exe` and its `RasPlotDriver.exe` child each accumulated 0.015625 CPU
seconds across two samples 60 seconds apart. Output file modification times
and sizes stayed unchanged, and no geometry or solver worker was observed.
A Session 0 bridge-conversion dialog is a suspected cause. The samples
recorded neither a dialog nor a Windows session ID.

**Multiple Reaches with Hydraulic Structures g02/p02** stayed excluded.
The ticket was retired after the two owned JunctionHydraulics processes were
stopped, before the Multiple Reaches retry started. The process observations
apply to JunctionHydraulics only. [Archived plan hashes and CPU samples](evidence/stock-702-session0-modal.json).

## 1D plan geometry in retained 7.0.2 stock examples

The Windows witnesses recorded in [PR #13](https://github.com/gpt-cmdr/ras-commander-fast-preprocess/pull/13)
were replayed with the updated compiler. Comparisons use dataset types, shapes and bytes.

| Stock plan and geometry | Bitwise datasets | Geometry produced |
|---|---:|---|
| UngagedAreaInflows p02, `Ungaged_area.g02` | 63/63 | The two plan gages add two cross sections and two stage/flow boundary nodes. The bundle replaces the 51 originally compared datasets and writes 12 internal-boundary datasets. |
| Simplified Physical Breaching p06, `L40_Levee_Outflow_H.g02` | 67/67 | The reach-head flow equation couples to the lateral storage tailwater. A full-width channel with horizontal roughness breaks accumulates effective areas and perimeters by roughness interval and uses the composite roughness numerator. |

The ungaged case keeps its authored `.p02` beside the geometry. Results for both cases also
match when the generated property and connectivity tables are removed from the compiler inputs.
The 14 previously bitwise stock witnesses remain bitwise. Writing both bundles back to
copies of their native HDFs preserved every dataset's bytes. The ungaged bundle retains the
authored section identities and verifies the target's auxiliary layout before writing.

## Storage-area association comparison replay

Use normal `all --compare --out <bundle>` on a completed projected US survey
foot (`PROJCS`) storage-area plus 2D (`SA+2D`) geometry with the qualified
association tables. Apply the enclosing bundle to a disposable copy with
`scripts/hdf_writeback.py`. The HEC-RAS 7.0.2 production scope covers
Deficit & Constant, single-soils Green-Ampt, land-cover/soils SCS Curve Number,
and Percent Impervious in projected `SA+2D` geometries; each newly promoted
`SA+2D` infiltration variant is qualified on 1 retained Windows HEC-RAS 7.0.2
fixture per variant (table below).

Use `all --compare --storage-association-replay` to inspect unqualified
layouts, including 1D storage-area geometries (such as the `LOCAL_CS` Beaver
derivative; no retained projected 1D storage-area-association 7.0.2 fixture is
qualified for production). Comparison-replay bundles and 1D storage-area
association bundles are comparison-only and are refused by
`scripts/hdf_writeback.py`. Mismatched geometry and association-layer CRS
families (for example a `LOCAL_CS` geometry paired with a `PROJCS`
classification layer) are refused fail-closed in both normal and
comparison-replay modes.

The following controlled derivatives of public HEC examples matched retained
Windows HEC-RAS 7.0.2 outputs in dataset type, shape, and bytes.

| Derivative | Scope | All emitted datasets | Storage-area datasets including Polygon Area | Topology gate |
|---|---|---:|---:|---|
| Bald Eagle g01 with Green-Ampt | Production (`SA+2D`, `PROJCS`) | 38/38 | 10/10 | All seven ordered 2D arrays and the mesh date preserved |
| Bald Eagle g01 with SCS Curve Number and two ordered classification dependencies | Production (`SA+2D`, `PROJCS`) | 33/33 | 8/8 | All seven ordered 2D arrays and the mesh date preserved |
| Beaver g01 with Deficit & Constant and Percent Impervious | Comparison-only (1D, `LOCAL_CS`) | 81/81 | 13/13 | All 21 ordered 1D arrays preserved and no 2D mesh |

The Beaver Percent Impervious output includes `Spiral Intensity Source
Factor`. Comparison replay supplies the float32 zero default for the witnessed
1D output schema when the source has no such column.

SI geometry, multipart storage-area polygons, and base or regional calibration
overrides on either association family are refused before a bundle is written.
[Known gaps](known-gaps.md#refusals-inside-qualified-classes).

## Carrier-free geometry HDF

The 7.0.2 Windows carrier-free comparison used the mesh-only datasets and
attributes from each pinned reference, the authored project files, and the
associated raster layers. The extractor and comparison helper are in
`test-support/cold_chain_hdf.py`. The extractor checks the allowlist
after reopening the stripped mesh. The comparison checks dataset paths,
datatypes, shapes, payload bytes, hard-link identity and HDF5 fill values,
including the fill definition and exact bits. The writer links
`/Geometry/GeomPreprocess/Property Tables` to
`/Geometry/Cross Sections/Property Tables`. Both paths resolve to the same
group and the same four datasets. The comparison helper follows local hard
and soft links, compares each link's type and any stored soft-link target,
and checks which paths share an object address within each file. It rejects
dangling links, cycles, and links to other files. The Windows 7.0.2 mesh and
property-table arrays
with custom fills use negative quiet NaN for floating-point data and the
minimum signed integer for int32 data. The comparison checks attribute
names, datatypes, shapes and bytes. It permits
different valid observation timestamps and reports each timestamp difference.

| HEC example | Comparison scope | Dataset paths | Attribute pairs |
|---|---|---:|---:|
| BaldEagleCrkMulti2D g09 | Entire HDF | 129 | 234 |
| BaldEagleCrkMulti2D g11 | Entire HDF | 155 | 316 |
| Weise_2D g08 | Entire HDF | 105 | 199 |
| Muncie g02 | 2D flow-area subtree of a derived 2D-only fixture | 34 | 120 |
| Muncie g04 | 2D flow-area subtree of a derived 2D-only fixture | 34 | 120 |

All five comparisons matched within their stated scope. The three full HDFs
passed `inspect` and `all --compare`. The mixed-reach writer is qualified
separately below.

The full 2D comparisons include the generated `Fake River` / `Fake Reach`
solver scaffold. Its two synthetic cross sections supply the property and
flow-distribution tables. The packed 76-byte node attributes use space-padded
ASCII fields of widths 16, 16, 8, 16 and 16, followed by an i32 solver node
type. The node mappings, reach connectivity and skyline arrays vary with the
2D connection and whether the first boundary belongs to the generated reach.
The root unit system follows the project. The 7.0.2 geometry header writes
`SI Units = "False"` for the SI example as well.


### Storage area with one gated weir to a 2D area

BaldEagle g12 matched all 130 dataset paths and 207 attribute pairs under
the observational timestamp allowlist. This covers the authored polygon and
elevation-volume curve, the connection and gate centerlines, and the
storage equation in the solver mappings. The comparison includes the raw
HDF5 datatypes, creation properties, fills and hard links. The geometry
uses projected US survey feet and a single-ring storage area without
calibration overrides.

Bridge openings and layouts with multiple storage areas remain outside
this scope.

### Storage outlet with internal 2D weirs

The Windows 7.0.2 Bald Eagle g01 and g13 references each contain a gated
storage-to-2D outlet and three ungated weirs internal to the 2D area. The
structure and profile tables follow authored connection order. The solver
network assigns node IDs to all four structures and an inter-area
connection only to the storage outlet. The live polyline walks reproduce
the default weir maps with 1,460 and 732 rows respectively. The authored
Manning region goes through the existing 2D calibration path. The native
blank class row is valid only at the start of the base Manning table.

### Structure-free 1D reach

The public `build-hdf` command built ModPuls g02 and g03 from their authored
project and geometry files alone. These examples use English units, one
reach, authored GIS cut lines, and explicit cross-section hydraulic table
grids. The writer generates bank and edge polylines, interpolation strip
TINs, cross-section property tables and solver mappings.

| HEC example | Dataset paths | Unique datasets | Attribute pairs | Link paths |
|---|---:|---:|---:|---:|
| ModPuls g02 | 84 | 80 | 88 | 103 |
| ModPuls g03 | 84 | 80 | 88 | 103 |

Both files passed `inspect` and `all --compare`. The Python full-file
comparator and raw Rust HDF5 export matched every dataset and link. The
87 semantic attribute pairs matched byte-for-byte. Only
`/Geometry@Geometry Time` used the observation timestamp allowance.
Each output matched all 176 interpolation strips, 8,614 XYZM rows,
12,765 ordered triangle rows, and 176 areas. The other two structure-free
cases in the 43-pin 1D ledger, Mixed Flow Regime g01 and Ungaged Area
Inflows g02, lack authored GIS cut lines and were refused.

### Single-reach free-outflow lateral weir

The public command built HagerLatWeir g04 from the authored project and
geometry files alone. The English-unit reach is straight. Each cross-section
cut has a vertex at the reach crossing and the bank stations are at the cut
endpoints. The single sharp-crested Hager weir uses the default centerline
alignment and discharges to an unmodeled outlet. The writer also generates
the legacy hydraulic table grids, structure profile, and lateral
connectivity from authored data.

| HEC example | Dataset paths | Unique datasets | Attribute pairs | Link paths |
|---|---:|---:|---:|---:|
| HagerLatWeir g04 | 99 | 95 | 86 | 118 |

The Python comparator and raw Rust HDF5 export matched all datasets and
links, including native storage and datatype messages. All 85 semantic
attribute pairs matched byte-for-byte. Only
`/Geometry@Geometry Time` used the observation timestamp allowance. The
output passed `inspect` and matched all 64 products in `all --compare`.

### Single-reach gated inline weir

The public `build-hdf` command built ContExp g01, g02, and g03 from
their authored project and geometry files alone. Each English-unit reach
has one broad-crested inline weir, a single sluice gate group, and
two gates. The writer generates the default structure centerline from
its bounding cuts and compiles the weir profile, gate tables, auxiliary
cross-section hydraulics, and solver connectivity.

| HEC example | Dataset paths | Unique datasets | Attribute pairs | Link paths |
|---|---:|---:|---:|---:|
| ContExp g01 | 105 | 101 | 99 | 126 |
| ContExp g02 | 105 | 101 | 99 | 126 |
| ContExp g03 | 105 | 101 | 99 | 126 |

The Python comparator and raw Rust HDF5 export matched all datasets and
links. All 98 semantic attribute pairs per geometry matched byte-for-byte.
Only `/Geometry@Geometry Time` used the observation timestamp allowance.
Each output passed `inspect` and matched all 64 products in `all --compare`.

### Mixed single-reach qualification witness

A test-only carrier-free witness compiles the authored reach, cross sections,
and broad-crested lateral weirs of the retained Windows 7.0.2 Muncie examples.
It uses the existing lateral connectivity, 1D table, and mixed solver topology
kernels. The witness accepts only authored inputs, raster layers, and the
stripped mesh. The comparison reads the pinned HDF after generation.

| HEC example | Original witness | With generated Mapper geometry | Reference dataset paths |
|---|---:|---:|---:|
| Muncie g02 | 134 | 142 | 144 |
| Muncie g04 | 141 | 149 | 151 |

The expanded witness emits every dataset path. The generated edge polyline
points and interpolation TIN points differ from the reference, and so does
the interpolation source hash. The right bound in `Geometry@Extents`
differs by one binary64 ULP from the value parsed from the authored viewing
rectangle. The test artifact omits the completion flag. The public mixed
`build-hdf` refusal remains in effect.


### 7.0.2 2D culvert endpoint cells

A retained Windows 7.0.2 geometry with ten 2D-to-2D culvert connections
qualified the scoped barrel-cell generator. Starting from the authored
geometry and mesh with both endpoint tables removed, generation, bundle
write-back to a new HDF, and readback matched all 18 upstream and 18
downstream records. The existing weir connectivity generator matched 42
rows associated with the ten connections.

Each endpoint table stores one packed record per barrel in authored row
order, using the structure, group, barrel, and mesh-local cell indices
followed by the interval from zero to the authored span. The four indices
are little-endian signed 32-bit integers. The two stations are little-endian
binary32. Both tables have unlimited maximum length, one full-table
chunk, gzip level 1, a default zero fill and no attributes.

CLI regression tests exercise the packed schema and the no-write refusal
for storage-area endpoints, unsupported layouts, rating curves, missing
explicit centerlines, multi-barrel groups and endpoints on or outside a
mesh boundary.

### Single-reach 1D and 2D geometry

The mixed writer uses one English-unit river reach with authored GIS cut lines
and explicit cross-section table grids, one US survey foot flow area, and
qualified weir-only laterals from the reach to that area. It uses the authored
reach, cuts, and bank stations to build the Mapper bank lines, edge lines, and
interpolation surfaces. It combines those datasets with the mesh property
tables, lateral weir connectivity, and mixed solver topology.

| HEC example | Bitwise dataset paths | Attribute paths | Link paths | Bitwise round-trip products |
|---|---:|---:|---:|---:|
| Muncie g02 | 144 | 227 | 167 | 78 |
| Muncie g04 | 151 | 234 | 174 | 86 |

Both outputs use `Complete Geometry = "True"` and pass `inspect`. The strict
comparison and raw HDF5 export match under the Muncie admission policy.
The policy drops `/Geometry@Geometry Time` and allows differences in
`/Geometry@Terrain File Date` and the sole flow area's `Data Date`,
`Property Tables Last Computed`, and `Terrain File Date`. For fresh carrier-free builds, `build-hdf` writes each bound raster layer's
modification time in compiling-host local time (using the `--local-tz` zone
rule with DST on the file's modification date, truncated to whole seconds)
identically to `/Geometry` and each 2D flow area; unbound layers emit no
binding or date attributes. The evidence class for each raster-date attribute
family is:

- **Terrain File Date:** native-proven fresh (`BaldEagleDamBrk.g12.hdf`,
  SHA-256 `0609d2ec…`, receipt-proven). Muncie `g02` (`be490e01…`) is cited as
  fresh-form, not receipt-proven.
- **Land Cover File Date / Date Last Modified:** native-proven when bound on
  shipped HEC outputs (`ArkansasPool2.p01.hdf` `ecec4eb2…`,
  `FixedBedSed.p04.tmp.hdf` `dd8fb3b0…`, `KLW_2D.p01.tmp.hdf` `8e2eb6cc…`,
  with `/Geometry` equal to `<Area>`). These are **not** fresh carrier-free
  builds — headless fresh native builds drop the land-cover association
  altogether (`Land Cover Filename` and `Layername` are absent as well) — so
  they prove the local-mtime format and value when Land Cover is bound.
- **Sediment Bed Material (all 3 levels):** native-proven when bound on shipped
  HEC outputs (`ArkansasPool2.p01.hdf` `ecec4eb2…`, `FixedBedSed.p04.tmp.hdf`
  `dd8fb3b0…`), with the same non-fresh caveat.
- **Infiltration / Percent Impervious / Soil:** native-attested at `<Area>` and
  `<Area>/<Layer>` only (`BaldEagleDamBrk.g09.hdf` `0b549aef…`). The
  `/Geometry` level is **inferred by analogy, not attested**. No L1 credit
  rests on the `/Geometry`-level value of these three families until a
  receipt-proven 7.0.2 build with those layers bound exists (see
  [Known gaps](known-gaps.md)).

When native HEC-RAS runs against an existing carrier `.g##.hdf` that already
carries `/Geometry` raster file dates, native preserves those carried
`/Geometry` values verbatim while rewriting area dates to local time;
comparisons against such carrier-staged native references keep a scoped
carry-forward timestamp exception on `/Geometry`. The geometry extents and both
lateral `Last Edited` fields must match exactly. Staging the authored geometry
file with a modification time later than the authored edits preserves those
values.

A separate timestamp control preserves the archived Muncie g04 geometry
modification time of 26 December 2019 at 14:53:42 UTC. With
`--local-tz America/Chicago` and a winter clock, both lateral `Last Edited`
fields are capped to `26Dec2019 08:53:42`.

### HEC-RAS 7.0.2 authored double conversion

The standalone 7.0.2 writer uses the Windows x86 decimal conversion for
view extents, river stations, and the fixed-width geometry coordinates it
reads from authored text. Existing-HDF land-cover comparison selects this
conversion by the 7.0.2 File Version. Earlier HEC-RAS profiles retain their
existing conversion path. Binary32 hydraulic fields and projection WKT
are outside this validation.

The implementation follows the MIT-licensed
[CoreCLR 2.2 x86 NumberToDouble routine](https://github.com/dotnet/coreclr/blob/v2.2.0/src/vm/i386/fptext.asm).
It uses integer arithmetic to model 64-bit significand arithmetic and
rounding to binary64. The Windows x86 .NET Framework 4.8.1 oracle matched all
1,050,000 deterministic decimal inputs, including 1,039,037 binary64 results.
The audit of all 69 retained stock pin pairs matched the oracle on 508,992
authored decimal tokens. The table records the numeric changes that
recovered a corresponding value in the retained geometry HDFs.

| HEC example | Authored field | Decimal | Previous bits | Parser and reference bits |
|---|---|---|---|---|
| Muncie g01, g02, g04 | Viewing Rectangle right | 413818.78591839 | 411941eb24c7ca59 | 411941eb24c7ca5a |
| Muncie g02, g04 | BreakLine Polyline X | 410015.654951687 | 4119067e9eaba7b1 | 4119067e9eaba7b0 |
| Beav_Culvert g01 | XS GIS Cut Line Y | 0.89408099929182 | 3fec9c4fc17dde23 | 3fec9c4fc17dde22 |
| Beav_Culvert g01 | XS GIS Cut Line X | 0.02537302499821 | 3f99fb62e2458835 | 3f99fb62e2458836 |
| Manning's n Calibration g01 | XS GIS Cut Line X | 1925924.83198386 | 413d6324d4fce4ed | 413d6324d4fce4ee |
| L40_Levee_Outflow_H g02 | Reach XY X | 5192734.72210585 | 4153cf07ae36fb75 | 4153cf07ae36fb74 |
| L40_Levee_Outflow_H g02 | Reach XY Y | 1732819.72981592 | 413a70d3bad53755 | 413a70d3bad53754 |
| L40_Levee_Outflow_H g02 | Reach XY Y | 1695743.32168542 | 4139dfff5259f9c7 | 4139dfff5259f9c6 |
| L40_Levee_Outflow_H g02 | Reach XY Y | 1609509.30714592 | 41388f254ea11d71 | 41388f254ea11d72 |

The retained Bald Eagle g06 perimeter contains a value one ULP from the
oracle's parse of the corresponding authored decimal. The geometry remains
outside the standalone writer scope. The audit distinguishes this stored
coordinate from the decimal conversion result.
