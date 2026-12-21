# Equivalence record (v0.2.0)

> **Experimental. Not for regulatory use.** Every equivalence claim below is backed by a
> retained verification receipt against native HEC-RAS output. Where no retained receipt or
> reference core count exists, the cell explicitly reads `unmeasured`.

This page covers **public models only** (HEC-RAS 7.0 example corpus, public USGS ScienceBase
models, and public regional-watershed and USGS 2D models). Non-public or restricted
models are omitted from the tables below. Where a non-public reference is recorded in the
frozen-geometry ledger ([docs/evidence/stock-702-windows-ledger.json](evidence/stock-702-windows-ledger.json)),
it appears there only as non-sensitive metadata and SHA-256 hashes (for example, the `BLE_A3`
`g01` 7.0.2 reference on `win702-b` was replayed on both **Linux `x86_64`** and **Windows `x86_64`**
against the 1-core Windows HEC-RAS 7.0.2 output: `12/12` emitted 2D datasets bitwise, `max ULP = 0`,
receipts `d014062e` and `2457ade1`).

## Replay platforms and receipts

| Receipt ID | Scope | Engine / Binary SHA-256 | Replay platform | Reference platform | Receipt SHA-256 |
|---|---|---|---|---|---|
| `RC020-70-LNX` | Full 70-row frozen-geometry ledger (`69` public stock HEC 7.0 + `1` ledger ref: `53` bitwise, `17` refused, `0` changed vs `0ab5254d`) | `ras-preprocess 0.2.0` (`9d1a3931`) | Linux `x86_64` | Windows HEC-RAS 7.0.2 (`win702-a`, `win702-b`) | `d014062e05225ef556b730136bf40e57273a5f437bd49b6c2ca1af8e247b48b8` |
| `RC020-70-WIN` | Full 70-row frozen-geometry ledger (`69` public stock HEC 7.0 + `1` ledger ref: `53` bitwise, `17` refused, `0` changed vs `0ab5254d`) | `ras-preprocess 0.2.0` (`f4e50a5b`, CI zip `a36ef997` / wheel `cf795ea9`) | Windows `x86_64` (Windows 11) | Windows HEC-RAS 7.0.2 (`win702-a`, `win702-b`) | `2457ade1a0d0fd18741d83363eb798bbfa4524b22354e2f2fe2aa2294fd08197` |
| `FP0a-69` | Baseline 69-geometry stock HEC 7.0 corpus (`52` bitwise, `3,123/3,123` emitted datasets, `17` refused) | `ras-preprocess 0ab5254d` (`e6885d16`) | Windows `x86_64` | Windows HEC-RAS 7.0.2 (`win702-a`) | `7daecb377d832387da391b68d058eb1daa6f48bd00dca14f11b85fa09462ab24` |
| `FP68-74` | Unified 74-case 1D full-HDF audit (`59` bitwise, `15` refused, `0` silent mismatches; includes 10 additional stock 1D plans and 12 public USGS ScienceBase plans) | `ras-preprocess bedb8cb7` (`261e6406`) | Windows `x86_64` | Windows HEC-RAS 7.0.2 (1-core captures for additional stock & ScienceBase plans) | `ea0aa30fd2b0cd651e349d048347ddd00848f2ce7e0fccc03e11ee81b62451d0` |
| `ELC-33` | Regional-watershed East Coastal `g03` mixed SA + 2D replay (`33/33` datasets bitwise on 7.0.1 and 7.0.2, including 12 storage-area association datasets + polygon areas) | `ras-preprocess aedce977` (`e8cfea0b`) | Windows `x86_64` | Windows HEC-RAS 7.0.1 & 7.0.2 Mapper | `974fd9c4b7bb2efbd6120e530bc899135fc8a6ac8589badf857140c406838f9d` |

**Tier definitions:**
- `bitwise`: every emitted geometry preprocessor dataset (and full written-back `.g##.hdf` where noted) matches native HEC-RAS byte-for-byte (`max ULP = 0`).
- `L2`: outside bitwise parity due to a documented, bounded residual or native nondeterminism (never credited as bitwise).
- `refused`: production scope guard exits with code `3`, emits a structured refusal JSON object, and writes no files.
- `unmeasured`: no retained native comparison receipt exists for that case or field (including reference core counts not recorded in stock Mapper/geometry captures).

## 1. Component-class scope summary

| Component class | HEC-RAS version | Tier | Reference core count | Evidence SHA | Notes |
|---|---|---|---|---|---|
| 2D flow areas (Stages 1–4, qualified Phase 1–3 terrain modifications, calibration regions) | 7.0.1, 7.0.2 | `bitwise` | `unmeasured` (stock Mapper) / `1` (1-core captures) | `d014062e` (`RC020-70-LNX`), `2457ade1` (`RC020-70-WIN`), `7daecb37` (`FP0a-69`) | Qualified scope; regional-watershed Vermilion `L-1` long-face race is `L2` ([native-defects.md](native-defects.md)). |
| 2D/2D connections (weir and bridge-opening modes; stored tables retained, `structures` verification) | 7.0.1, 7.0.2 | `bitwise` | `unmeasured` | `d014062e` (`RC020-70-LNX`), `2457ade1` (`RC020-70-WIN`), `974fd9c4` (`ELC-33`) | Hydraulic rating families kept as stored; 2D bridge geometry profile reconstruction deferred. |
| Mixed Storage Area + 2D (including qualified 7.0.2 SA association tables and single SA-to-2D weir) | 7.0.1, 7.0.2 | `bitwise` | `unmeasured` | `d014062e` (`RC020-70-LNX`), `2457ade1` (`RC020-70-WIN`), `974fd9c4` (`ELC-33`) | `BaldEagleCrkMulti2D g01/g12/g13` and `regional-watershed ELC g03` (`33/33`). |
| Mixed single-reach 1D/2D with weir-only laterals | 7.0.2 | `bitwise` | `unmeasured` | `d014062e` (`RC020-70-LNX`), `2457ade1` (`RC020-70-WIN`) | `Muncie g02/g04`. Mixed geometries with bridges (`BaldEagleCrkMulti2D g06/g08/g10`) remain refused. |
| 1D reaches, cross sections (closed lids, pilot channels, Mode 0/1 obstructions <= 2 blocks, `5H:1V` composite channel `n_c`), junctions, storage areas, lateral structures, inline weirs/gates/unrated culverts, qualified 1D pumps, qualified ungaged inflows, L40 SA breach | 7.0.2 | `bitwise` | `unmeasured` (stock `FP0a`) / `1` (1-core `FP68-74`) | `d014062e` (`RC020-70-LNX`), `2457ade1` (`RC020-70-WIN`), `ea0aa30f` (`FP68-74`) | Replayed on both Linux `x86_64` and Windows `x86_64` against Windows 7.0.2 references. |
| 1D SA/SA connections (unrated, broad-crested weir-only rating families, level single-box culvert rating family) | 7.0.2 | `bitwise` | `unmeasured` / `1` | `d014062e` (`RC020-70-LNX`), `2457ade1` (`RC020-70-WIN`), `ea0aa30f` (`FP68-74`) | `Beaver_LS_SAConn`, `Manning'snCalibra`, `PumpRule`, `OrleansEx`. |
| 1D culverts (qualified single-reach box and ordered box + circular pipe groups) | 7.0.2 | `bitwise` | `unmeasured` / `1` | `d014062e` (`RC020-70-LNX`), `2457ade1` (`RC020-70-WIN`), `ea0aa30f` (`FP68-74`) | `Beav_Culvert`, `BeaverSALeak`, `CulvertFlap`. Fall River / West Fork remain refused. |
| 1D bridges (standalone flat-soffit, single opening, low-flow standard step, pressure-weir `Use High Standard Step = 0`, Average Conveyance) | 7.0.2 | `bitwise` | `1` | `ea0aa30f` (`FP68-74`) | `beaver p03/g01` (`104/104` full HDF). All other 1D bridge classes remain refused. |
| Pipe networks, conduits, nodes, and in-network pump stations (excluding `conduit-reroute` below) | 7.0.2 | `bitwise` | `unmeasured` | `docs/validation.md#p1-pipe-networks` | Non-7.0.2 pipe geometries refused fail-closed (`pipe-network-file-version`). |
| Pipe networks — `conduit-reroute` fixture (`Cell Polygons Points`) | 7.0.2 | `L2` | `unmeasured` | `docs/validation.md#p1-pipe-networks` | Three `Cell Polygons Points` rows differ by 1 ULP; all other pipe tables match bitwise. |
| Refused classes: unqualified 1D bridges (momentum, Yarnell, WSPRO, `Use High Standard Step != 0`, sloped/compound soffits, stepped piers/abutments, widening pier caps, active encroachments), unqualified 1D culverts (Fall River, West Fork), multiple openings, mixed 1D/2D with bridges, rated inline structures, non-7.0.2 1D/pipes, SA-only geometries, SA calibration overrides, other structures | 7.0.2 | `refused` | `unmeasured` / `1` | `d014062e` (`RC020-70-LNX`), `2457ade1` (`RC020-70-WIN`), `ea0aa30f` (`FP68-74`) | Exit code `3`, zero files written; see [known-gaps.md](known-gaps.md). |

## 2. Public HEC-RAS 7.0 example corpus (69 stock geometries, re-verified on `0.2.0` Linux & Windows `x86_64`)

Every stock geometry below was re-verified on `ras-preprocess 0.2.0` on both **Linux `x86_64`**
(binary `9d1a3931`, receipt `d014062e`) and **Windows `x86_64`** (binary `f4e50a5b`, receipt
`2457ade1`) against its retained Windows HEC-RAS 7.0.2 reference (`win702-a`), matching the
`0ab5254d` baseline (`7daecb37`) case-for-case (`52` bitwise, `17` refused, `0` changed).
Because the stock `GeomPreprocessor` captures did not record an explicit processor core count,
reference core count is recorded as `unmeasured` here (explicit 1-core plan captures are in Section 3).

| Class or model | Geometry / Plan | HEC-RAS version | Tier | Reference core count | Replay platform | Evidence SHA | Notes |
|---|---|---|---|---|---|---|---|
| BaldEagleCrkMulti2D | `g01` / `p02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `51728ee1`) | 21/21 emitted datasets bitwise |
| BaldEagleCrkMulti2D | `g03` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `4edc05de`) | 20/20 emitted datasets bitwise |
| BaldEagleCrkMulti2D | `g06` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `1fb9df61`) | refused (bridges in mixed 1D/2D geometry) |
| BaldEagleCrkMulti2D | `g08` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `43eef92b`) | refused (bridges in mixed 1D/2D geometry) |
| BaldEagleCrkMulti2D | `g09` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `81b05041`) | 28/28 emitted datasets bitwise |
| BaldEagleCrkMulti2D | `g10` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `8c6b70c7`) | refused (bridges in mixed 1D/2D geometry) |
| BaldEagleCrkMulti2D | `g11` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `b808e3a0`) | 24/24 emitted datasets bitwise |
| BaldEagleCrkMulti2D | `g12` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `fd7c5c54`) | 13/13 emitted datasets bitwise |
| BaldEagleCrkMulti2D | `g13` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `49e4901f`) | 21/21 emitted datasets bitwise |
| Balde Eagle Creek | `g01` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `e2ef656a`) | refused (1D bridges) |
| Baxter RAS Mapper | `g02` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `2a2f5c85`) | refused (1D bridges) |
| ContractionExpansionMinorLosses | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `d35ae73d`) | 64/64 emitted datasets bitwise |
| ContractionExpansionMinorLosses | `g02` / `p03` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `9452f95f`) | 64/64 emitted datasets bitwise |
| ContractionExpansionMinorLosses | `g03` / `p04` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `29ccb0f1`) | 64/64 emitted datasets bitwise |
| Culvert Hydraulics | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `213ce6f6`) | 66/66 emitted datasets bitwise |
| Culverts with Flap Gates | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `652a4c8d`) | 66/66 emitted datasets bitwise |
| Dam Breaching | `g01` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `91b7a990`) | refused (1D bridges) |
| Dam Breaching | `g02` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `fd0fc578`) | refused (1D bridges) |
| Dam Breaching | `g03` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `f8ba997b`) | refused (1D bridges) |
| Elevation Controled Gates | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `a0b2487c`) | 64/64 emitted datasets bitwise |
| Example 17 - Unsteady Flow Application | `g01` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `7a55e8b9`) | refused (1D bridges, culverts) |
| Example 18 - Advanced Inline Structure | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `201ce37f`) | 66/66 emitted datasets bitwise |
| Example 19 - Hydrologic Routing - ModPuls | `g02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `77088f04`) | 51/51 emitted datasets bitwise |
| Example 19 - Hydrologic Routing - ModPuls | `g03` / `p06` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `ec32dc47`) | 51/51 emitted datasets bitwise |
| Example 20 - HagerLatWeir | `g02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `ea7de6b5`) | 64/64 emitted datasets bitwise |
| Example 20 - HagerLatWeir | `g04` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `c78f36f2`) | 64/64 emitted datasets bitwise |
| Example 20 - HagerLatWeir | `g05` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `6649117a`) | 64/64 emitted datasets bitwise |
| Example 21 - Overflow Gates | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `f19a1505`) | 64/64 emitted datasets bitwise |
| Example 21 - Overflow Gates | `g02` / `p02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `cfa95f06`) | 64/64 emitted datasets bitwise |
| Example 21 - Overflow Gates | `g03` / `p05` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `ee9f0a36`) | 67/67 emitted datasets bitwise |
| Example 21 - Overflow Gates | `g04` / `p06` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `90d7cd01`) | 64/64 emitted datasets bitwise |
| Example 21 - Overflow Gates | `g05` / `p07` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `49d80f1b`) | 64/64 emitted datasets bitwise |
| Example 22 - Groundwater Interflow | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `3ed3f1d6`) | 68/68 emitted datasets bitwise |
| Example 22 - Groundwater Interflow | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `b9e87e0a`) | 68/68 emitted datasets bitwise |
| Example 22 - Groundwater Interflow | `g02` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `ac5e155f`) | refused (1D bridges, culverts) |
| Example 23 - Urban Modeling | `g04` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `02e70a11`) | 69/69 emitted datasets bitwise |
| Example 24 - Mannings-n-Calibration | `g01` / `p02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `b8aa46bb`) | 105/105 emitted datasets bitwise |
| Inline Structure with Gated Spillways | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `ae26550c`) | 64/64 emitted datasets bitwise |
| Internal Stage and Flow Boundary Condition | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `32c9894d`) | 64/64 emitted datasets bitwise |
| JunctionHydraulics | `g01` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `0ced9703`) | refused (1D bridges, culverts) |
| JunctionHydraulics | `g02` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `08b4a9ac`) | refused (1D bridges, culverts) |
| Lateral Strcuture with Gates | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `ef525ff1`) | 66/66 emitted datasets bitwise |
| Lateral Structure connected to a River Reach | `g01` / `p01` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `15561a54`) | refused (1D bridges, culverts) |
| Lateral Structure Overflow Weir | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `116c90c7`) | 66/66 emitted datasets bitwise |
| Lateral Structure with Culverts | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `b6716ee4`) | 66/66 emitted datasets bitwise |
| Lateral Structure with Culverts and Gates | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `7ce2d363`) | 66/66 emitted datasets bitwise |
| Levee Breaching | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `8ac2e39b`) | 66/66 emitted datasets bitwise |
| Mixed Flow Regime | `g01` / `p02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `9d523c76`) | 51/51 emitted datasets bitwise |
| Multiple Reaches with Hydraulic Structures | `g01` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `98efe316`) | refused (1D bridges, culverts) |
| Muncie | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `44410b32`) | 67/67 emitted datasets bitwise |
| Muncie | `g02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `e393ffbe`) | 78/78 emitted datasets bitwise |
| Muncie | `g04` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `4beab591`) | 86/86 emitted datasets bitwise |
| NavigationDam | `g02` / `p02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `8e52fed3`) | 64/64 emitted datasets bitwise |
| NavigationDam | `g02` / `p03` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `b93e26a8`) | 64/64 emitted datasets bitwise |
| Pumping Station | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `80ce86c8`) | 67/67 emitted datasets bitwise |
| Pumping Station with Rules | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `e9ad4e03`) | 65/65 emitted datasets bitwise |
| Pumping Station with Rules | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `e19332c8`) | 67/67 emitted datasets bitwise |
| Rule Operations | `g01` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `8f04a399`) | refused (1D bridges) |
| Rule Operations | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `a9f9db74`) | 67/67 emitted datasets bitwise |
| Rule Operations | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `e1985598`) | 64/64 emitted datasets bitwise |
| Rule Operations | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `3996256d`) | 64/64 emitted datasets bitwise |
| Simplified Physical Breaching | `g01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `2cec29b3`) | 66/66 emitted datasets bitwise |
| Simplified Physical Breaching | `g02` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `e95ab994`) | refused (1D bridges) |
| Simplified Physical Breaching | `g02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `c9a3b54b`) | 67/67 emitted datasets bitwise |
| Storage Area Hydraulic Connection | `g01` / `p01` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `94c5bfce`) | 69/69 emitted datasets bitwise |
| UngagedAreaInflows | `g02` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `df02fa41`) | 63/63 emitted datasets bitwise |
| Unsteady Flow Encroachment Analysis | `g01` | 7.0.2 | `refused` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `9aa86490`) | refused (1D bridges) |
| Unsteady Sediment with Concentration Rules | `g03` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `835f350a`) | 66/66 emitted datasets bitwise |
| Weise_2D | `g08` | 7.0.2 | `bitwise` | `unmeasured` | Linux & Windows `x86_64` (vs Windows 7.0.2) | `d014062e` / `2457ade1` (HDF `68f59eb3`) | 22/22 emitted datasets bitwise |

### Excluded or unmeasured stock HEC-RAS 7.0 geometries

| Class or model | Geometry / Plan | HEC-RAS version | Tier | Reference core count | Replay platform | Evidence SHA | Notes |
|---|---|---|---|---|---|---|---|
| BaldEagleCrkMulti2D | `g02` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | Not re-verifiable in stock 7.0.2 corpus sweep (`stock-702-windows-ledger.md`). |
| Bridge Hydraulics (`beaver`) | `g01` / `p03` | `7.0.2` | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `5044dfc1`) | Outside the 69-geometry stock sweep; verified `104/104` full HDF in `FP68-74` (standalone flat-soffit 1D bridge). |
| Chippewa_2D | `g01` / `p02` | `unmeasured` (7.0.2 stock) | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | Not re-verifiable in stock 7.0.2 sweep; 7.0.1 CI fixture parity in [validation.md](validation.md#313-chippewa_2d). |
| DavisStormSystem | `g02` / `p02` | `unmeasured` (7.0.2 stock) | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | Not re-verifiable in stock 7.0.2 sweep; 7.0.2 converted 2D + pipes in [validation.md](validation.md#314-davis). |
| Manning'snCalibra | `g01` / `p03` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | Automatic Manning's n calibration ruled out of scope; `.g01.hdf` not replayed separately for `p03`. |

## 3. Additional public HEC-RAS 7.0 1D plans (1-core Windows 7.0.2, unified audit `FP68-74`)

These public stock 1D plans (not keyed in the 69-geometry stock sweep above) were verified with
full-HDF write-back byte comparison against retained one-core Windows HEC-RAS 7.0.2 captures
(receipt `ea0aa30f`).

| Class or model | Geometry / Plan | HEC-RAS version | Tier | Reference core count | Replay platform | Evidence SHA | Notes |
|---|---|---|---|---|---|---|---|
| Bridge Hydraulics (`beaver`) | `g01` / `p03` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `5044dfc1`) | 104/104 full HDF datasets bitwise |
| 3ReachUnsteady | `g02` / `p02` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `70f6d83d`) | 84/84 full HDF datasets bitwise |
| JunctionHydraulics | `g04` / `p03` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `5cb95e9d`) | 82/82 full HDF datasets bitwise |
| JunctionHydraulics | `g03` / `p04` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `d45b3b94`) | 82/82 full HDF datasets bitwise |
| Overflow Gates (`Overflow`) | `g01` / `p03` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `eda3e1b0`) | 99/99 full HDF datasets bitwise |
| Overflow Gates (`Overflow`) | `g01` / `p04` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `2ab411fc`) | 99/99 full HDF datasets bitwise |
| UngagedAreaInflows (`Ungaged_area`) | `g02` / `p03` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `8c3c8ed7`) | 78/78 full HDF datasets bitwise |
| UnsteadyEncroachment | `g01` / `p02` | 7.0.2 | `refused` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `a59cdf6e`) | refused (`1d-bridges-refused`) |
| Manning'snCalibra | `g01` / `p01` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `a2579177`) | 155/155 full HDF datasets bitwise |
| Manning'snCalibra | `g01` / `p04` | 7.0.2 | `refused` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `8b306f35`) | refused (`1d-plan-geometry-refused`) |
| Manning'snCalibra | `g01` / `p05` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `232a77b9`) | 155/155 full HDF datasets bitwise |

## 4. Public USGS ScienceBase 1D corpus (Puerto Rico, 15 plans)

Public USGS ScienceBase 1D unsteady models (Rio Toro Negro Lower/Upper Reach and Rio Grande de
Manati Lower Reach), verified against retained one-core Windows HEC-RAS 7.0.2 captures in
unified audit `FP68-74` (receipt `ea0aa30f`). Three plans without retained native results are
explicitly marked `unmeasured`.

| Class or model | Geometry / Plan | HEC-RAS version | Tier | Reference core count | Replay platform | Evidence SHA | Notes |
|---|---|---|---|---|---|---|---|
| RioToroNegroLowerReach (`TN01`) | `g01` / `p01` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `4a332e8b`) | 78/78 full HDF datasets bitwise |
| RioToroNegroLowerReach (`TN03`) | `g01` / `p03` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `8b4570de`) | 78/78 full HDF datasets bitwise |
| RioToroNegroLowerReach (`TN06`) | `g01` / `p06` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `91a67a2d`) | 78/78 full HDF datasets bitwise |
| RioToroNegroLowerReach (`TN07`) | `g01` / `p07` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `b8727e36`) | 78/78 full HDF datasets bitwise |
| RioToroNegroLowerReach (`TN08`) | `g01` / `p08` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `554cdec7`) | 78/78 full HDF datasets bitwise |
| RioToroNegroUpperReach (`TU05`) | `g01` / `p05` | 7.0.2 | `bitwise` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `8c0c3926`) | 103/103 full HDF datasets bitwise |
| RioGrandeManatiLowerReach (`MN01`) | `g01` / `p01` | 7.0.2 | `refused` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `999fde88`) | refused (`unqualified-geometry-components`: compound soffit / pier cap) |
| RioGrandeManatiLowerReach (`MN02`) | `g02` / `p02` | 7.0.2 | `refused` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `85e111a3`) | refused (`unqualified-geometry-components`: compound soffit / pier cap) |
| RioGrandeManatiLowerReach (`MN03`) | `g01` / `p03` | 7.0.2 | `refused` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `7378b46f`) | refused (`unqualified-geometry-components`: compound soffit / pier cap) |
| RioGrandeManatiLowerReach (`MN06`) | `g01` / `p06` | 7.0.2 | `refused` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `6f319d62`) | refused (`unqualified-geometry-components`: compound soffit / pier cap) |
| RioGrandeManatiLowerReach (`MN07`) | `g01` / `p07` | 7.0.2 | `refused` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `bedbd128`) | refused (`unqualified-geometry-components`: compound soffit / pier cap) |
| RioGrandeManatiLowerReach (`MN09`) | `g02` / `p09` | 7.0.2 | `refused` | `1` | Windows `x86_64` | `ea0aa30f` (HDF `e83ccc95`) | refused (`unqualified-geometry-components`: compound soffit / pier cap) |
| RioToroNegroUpperReach (`TU01`) | `g01` / `p01` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | No retained native 7.0.2 result. |
| RioToroNegroUpperReach (`TU03`) | `g01` / `p03` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | No retained native 7.0.2 result. |
| RioToroNegroUpperReach (`TU04`) | `g01` / `p04` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | `unmeasured` | No retained native 7.0.2 result. |

## 5. Additional public 2D and mixed SA + 2D models

| Class or model | Geometry | HEC-RAS version | Tier | Reference core count | Replay platform | Evidence SHA | Notes |
|---|---|---|---|---|---|---|---|
| Regional-watershed East Coastal (`RM-03`, `EC_ECoastal`) | `g03` | `7.0.1`, `7.0.2` | `bitwise` | `unmeasured` | Windows `x86_64` | `974fd9c4` / `2cbdabc1` | `33/33` datasets bitwise on both 7.0.1 and 7.0.2 (`20` 2D + `12` SA associations + polygon areas); see [elc-sa-associations-replay.json](evidence/elc-sa-associations-replay.json). |
| Regional-watershed Vermilion (`RM-04`, `VE_VermilionRiver`) | `g09` | `7.0.1`, `7.0.2` | `L2` | `unmeasured` | Windows `x86_64` | `unmeasured` (summary in [validation.md §3.4](validation.md#34-regional-watershed-vermilion)) | `18/20` bundle datasets bitwise; `6` long faces (> 1,000 pts) vary in native due to `L-1` long-face integration race ([native-defects.md](native-defects.md)). |
| USGS Scott AFB (`RM-01`, `SAFB_RAS2D`) | `g01` | `7.0.1`, `7.0.2` | `bitwise` | `unmeasured` | Windows `x86_64` | `unmeasured` (summary in [validation.md §3.1](validation.md#31-scott-afb-usgs-safb)) | `12/12` bundle datasets bitwise on 7.0.2; all stages bitwise on 7.0.1. |

## 6. Deferred unproven items (not admitted in `0.2.0`)

The following items remain unproven against native HEC-RAS as of the `0.2.0` feature freeze and
are explicitly excluded from `0.2.0` equivalence claims (see [known-gaps.md](known-gaps.md)):

- **Position 4 (`Butte Cr. 0.22` momentum & `Fall River 10.1` culvert):** `3ReachUnsteady g01`,
  `3Reach_with_Lat g01`, `JunctionHydraulics g01`/`g02`, and `GroundwaterInterac g02` stay refused.
- **Position 5 (refused 1D bridge classes):** `Diamond g01`, `UnsteadyEncroachment g01`,
  `Canal g01`, `Rio Grande de Manati` (`MN01`–`MN09`), and `Kentwood` multiple openings stay refused.
- **`Kalamazoo g03` 8-face Manning's n tie-break:** 8 faces differ from deterministic native 7.0.2; deferred to the next release.
- **Stored-mesh 5.x/6.x to 7.0.2 structure/weir recomputation:** 2D flow-area property tables on
  refreshed 7.0.2 references match bitwise (`12/12` on `BLE_A3 g01`, replayed on both Linux
  `x86_64` receipt `d014062e` and Windows `x86_64` receipt `2457ade1` against 1-core Windows
  7.0.2); stored-mesh structure and weir recomputation from 5.x/6.x source meshes remains outside
  `0.2.0` scope.
- **Draft work deferred to next version:** `#17` (1D multiple openings), `#38` and `#41`
  (internal 2D bridge geometry/roadway profiles), and `#60` (standalone pipe-free 2D pump cell tables).
