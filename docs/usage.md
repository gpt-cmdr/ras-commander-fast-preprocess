# Usage

How to build and run `ras-preprocess`, what each subcommand writes, the geometry scope and its refusals, HEC-RAS version handling, and where the fixtures and data live. The [README](../README.md) gives the overview; [known gaps](known-gaps.md) lists every refused class.

## Running the Rust preprocessor

For 1D-only HEC-RAS 7.0.2 geometries, `ras-preprocess all <g.hdf> --out DIR`
(or `xs-htab <g.hdf> --out DIR`) computes every 1D cross-section table (HTAB,
reach and junction cells, flow distribution, section properties) into
`DIR/1d`. `scripts/xs_tables/write_back.py` writes the tables into a new
geometry or plan HDF in the native layout. `xs-htab <g.hdf-or-p.hdf> --compare`
compares them with the stored native tables. Every computed value is bitwise
on the five 7.0.2 fixtures, permanent ineffective-flow blocks included, and
HEC-RAS 7.0.2 computes plans from the written files. Since `14c6636` no item
of any fixture is refused, West Fork Calcasieu's 1,808 sections included, and
its structure-free variant qualifies. A geometry with any refused section,
cell or junction (for example Junction Hydraulics without its plain-text
geometry, which fixes the junction endpoint order) is refused as a whole.
The writer caps
each chunk at min(floor(50,000 / W), 120 x sections) rows for the slice
datasets, as 7.0.2 does. Set `RAS_PREPROCESS_XS_FIXTURES`
to override the fixture root for the 1D tests. See the
D1 qualification record.

Build with a target directory on a local disk (the H: share breaks build scripts), then stage the model on a local disk before running or benchmarking it. On a CLB host, D: is the local disk with room for large terrains; see I/O profiling.

```text
set CARGO_TARGET_DIR=a local work folder
cargo build --release -p ras-commander-fast-preprocess-cli
python scripts/stage_local.py <model>\<name>.g01.hdf a local work folder
ras-preprocess all    a local work folder --out <bundle_dir> [--compare] [--threads N] [--sort introsort|legacy] [--stitch-tin-type-id T] [--correct-rotated-ellipse-crossings] [--correct-composite-mask] [--hecras-network-share-mfn-drop] [--correct-green-ampt-optional] [--hecras-workers N] [--hecras-processors P] [--rebuild-pipes] [--power-body host|l9|legacy]
ras-preprocess stage1 <g.hdf> --out s1.hdf [--compare] [--chain-stage3] [--sort introsort|legacy] [--correct-rotated-ellipse-crossings]
ras-preprocess stage4 <g.hdf> --out s4.hdf [--compare] [--stitch-tin-type-id T]
```

- `stage_local.py` copies the geometry HDF and everything the preprocessor reads for it. It resolves terrain, land cover, infiltration and soils from the geometry HDF attributes, the layer HDFs and the `.rasmap`. It keeps the relative layout, verifies SHA-256 and never writes to the source.
- `all` runs Stages 1–4 in one process, with one geometry read, one terrain open and one shared tile cache. Stage 1 and the terrain half of Stage 4 run in one sweep, so each terrain tile is decoded about once; the Stage 4 clamp to the face minima follows Stage 3 (workstream I). `RAS_PREPROCESS_ALL_SWEEP=separate` runs the stages one after the other instead. `--out` writes a write-back bundle for `scripts/hdf_writeback.py`. `--compare` reports bitwise parity for each stage against the native tables stored in the input.
- `all` also writes the Manning's n calibration regions, `Geometry/Land Cover (Manning's n)`. The regions come from the `LCMann Region` records of the plain-text `.g##` beside the HDF, else from the regions already in the HDF. The group holds `Attributes`, `Polygon Info/Parts/Points`, `Calibration Table`, `Internal Cells`, `Internal Faces` and `External Faces`.
  - The bundle lists them in `manifest.json` under `geometry_datasets` (full HDF path, NumPy dtype string, shape, file; compound records packed, strings null-padded).
  - With `--compare`, `land_cover_regions` reports byte equality and equivalence. For HEC-RAS 7.0.1, equivalence permits `Internal Cells` to reorder within each region and spatial bin. For 6.6 and 7.0.2, every dataset must match bitwise. Use `--region-oracle-version` to select the producer version when it differs from the HDF label.
  - `scripts/hdf_writeback.py` writes these datasets into an existing staged geometry HDF. See [calibration-region comparison and write-back](validation.md#calibration-region-comparison-and-write-back).
- `--sort introsort|legacy` (on `stage1` and `all`; default `introsort`): selects the `.NET` `List<T>.Sort` tie order for Stage 1 face profiles. Use `introsort` (the default) for HEC-RAS plan-compute outputs and post-`ras-commander` PR #895 pythonnet recomputes; use `--sort legacy` when comparing against pre-PR #895 or unconfigured legacy-target pythonnet `RasMap.recompute_property_tables` oracles (see [validation.md](validation.md#21-native-oracle-procedure)).
- `--stitch-tin-type-id <T>` (on `stage4` and `all`; default `9`): overrides the CLR runtime type id `t` mixed into Stage 4 stitch-TIN edge hashes (`K(t) = t·711650207 + 2506965631 mod 2^32`, defect N-3 in [native-defects.md](native-defects.md#n-3-stitch-edge-order-uses-a-process-assigned-type-id)) for diagnostic parity verification against a native oracle from another host or `.NET` process.
- `--units`: by default Stage 3 uses the US conveyance constant 1.486 on every model, SI included, as native HEC-RAS 7.0.1 does. `--units root` takes the constant from the root `Units System` (1.0 for SI). `--units us|si` force either constant.
- **Former `--mode native|corrected`** (hidden). `native` uses the defaults. `corrected` enables `--correct-composite-mask` and defaults `--units` to `root`. The report's `mode` is `corrected` when the Composite LC mask correction is requested and `native` otherwise.
- Terrain modifications (the terrain HDF's `/Modifications`, including clone terrains that reach their data through HDF5 external links) are applied in Stage 1 (face profiles) and Stage 4 (cell tables), including where they cross faces (workstreams K, L, M, N, O).
  - **Supported:** polygons (SetValue, SetIfHigher, SetIfLower, Add) with a constant value, interior or perimeter control points, boundary elevations from a stored profile or sampled from the terrain, single-part `Use ShapeFile Z Elevations` (3-col `[X, Y, Z]` or 4-col `[X, Y, Z, M]`), and multi-part polygons (islands and holes, copying native TIN and Clipper buffer flattening); polygon layers of 48 or more polygons, in native's spatial-index order; circles and ellipses, rotated or not (Stage 1 copies HEC-RAS's rotated-ellipse defect W-1 by default; `--correct-rotated-ellipse-crossings` corrects it; workstream W); `Rectangle`, `Triangle`, `Pier`, and `Tree` affine modification layers; channels and levees (straight or bent, with a stored profile, a profile-less terrain profile, control points, or Max Reach below Top Width), lone and joined ground-line systems (Stage 1 follows HEC-RAS 7.0.2 for features after a multi-member system; see [HEC-RAS version compatibility](#hec-ras-version-compatibility)); several layers and priorities.
  - **Phase 3:** a single cached `Encroachment Polygon` with unavailable results references, or a single `Levee1` with a complete US-customary crest profile and trapezoidal control sections. Both use `SetIfHigher`.
  - **Refused, with each layer and its form named:** Phase 3 layers outside the [qualified singleton forms](validation.md#phase-3-encroachment-and-legacy-levee); multi-part polygons with `Use ShapeFile Z Elevations` (native throws `IndexOutOfRangeException`) or terrain-sampled `Generate Boundary Elevations`; single-part shape-file-Z polygons missing finite Z coordinates when `Generate Boundary Elevations = 0`; named ground-line systems whose layer has control points; boundary elevations sampled from the terrain under HEC-RAS 6.6. At run time, a non-circular ellipse whose face crossing has a zero binary32 discriminant (an exact float tangent) is an error naming the layer, feature, face and segment: native HEC-RAS throws an exception there and writes no tables.
  - **Known residuals:** where several control points snap to the same end station of a levee, native picks one by its control-point quadtree order, which is not established; Rust takes the last in ID order (regional-watershed ELC: 2 of 121,896 faces, workstream P).
- Pipe networks (**qualified for HEC-RAS 7.0.2 only**): `ras-preprocess pipes <g.hdf>` regenerates the pipe mesh and tables of a geometry labelled `HEC-RAS 7.0.2 October 2026`. `--compare-to <native.g.hdf>` compares them with a native geometry per dataset (shape, dtype, bytes). `pipes --out <dir>` writes a pipe bundle (with `--terrain` for a detached geometry), and `scripts/pipe_networks/write_back.py` writes it into a new geometry HDF. `all --compare` includes the stored pipe datasets; `all --out` retains current 7.0.2 or pinned pipe tables and refuses stale ones by default. Add `--rebuild-pipes` to include regenerated, unpinned pipe products in a `pipes/` sub-bundle for the same writer. A pipe network in any other File Version (7.0.1, 6.x or a missing label) is refused, even with `--allow-unqualified-component`: re-save or convert the project in HEC-RAS 7.0.2 first (`scripts/pipe_networks/convert_to_702.py` does this through RAS Commander). Pump stations in a 7.0.2 pipe geometry are qualified: `pipes` rebuilds their `Inlet Cells` and `Outlet Cells`, which the bundle carries, and reports its rebuild of the stage-C pump records (`pump_connection_tables`) without writing them. `--correct-node-terrain-mods` is the opt-in correction for native defect P1-7. See workstream P1.
- Stage 2 layers: a geometry association (`Land Cover`, `Infiltration`, `Percent Impervious`, ...) is the referenced file, or, when that does not exist, the file of the same name in `External Dependencies` beside the geometry HDF, as native 7.0.1 does; anything else is refused, as native writes no tables then. Virtual infiltration layers over one or two dependencies, and the geometry's infiltration and percent-impervious calibration (`Base Overrides`, region `Variables`), are applied (workstream P).
- **Thread count (`--threads N`):** On an 8+ core host, **`--threads 6`** is typically the best single-job balance of speed and parallel efficiency (`61%–77%` efficiency across the six standard `192k–1.51M`-cell 2D BLE models, capturing `82%–93%` of 8-thread speed while leaving 2 cores for OS/I/O; separately, modification-heavy `ug3` captures `96%`). Use **`--threads 4`** for concurrent multi-model batches, small (`< 50k`-cell) models, or terrain-modification / calibration-region-heavy models (such as Upper Guadalupe 3, where serial uninstrumented post-stage work dominates). This guidance is typical, not universal; scale down on hosts with fewer cores. All 10 benchmarked models were verified `100%` cross-thread byte-deterministic across the tested thread counts `1, 2, 4, 6, 8`. See the [2026-12-04 EST / 2026-12-05 UTC thread-scaling, per-stage & peak-memory benchmark](benchmarks/2026-12-04-thread-scaling.md) for the full 10-model measurements, model-set inclusion/exclusion notes, and native HEC-RAS worker-thread sensitivity.
- Benchmarks: the per-stage benchmark and summary tooling for the BLE models is internal (not part of the published tree); `ras-preprocess all <g.hdf> --compare --threads N` reports the per-stage times it measures.
- Linux: the workspace builds and tests unchanged for `x86_64-unknown-linux-gnu`. Its outputs are byte-identical to the Windows build. `scripts/slurm/` builds, checks parity and benchmarks on an exclusive node of the CLB Slurm cluster, in a pinned Rust Apptainer image. On linux-node-a-slurm (i7-11700K), `all` at eight threads takes 16.9 s on TF and 59.9 s on Cummins 1 m. Native HEC-RAS 7.0.1 with one worker takes 525.9 s and 5,775 s (contended) on a CLB host, which has the same CPU model (workstream I).

## Write 1D tables to a staged geometry

```sh
ras-preprocess write-back-1d COPY/Model.g01.hdf --hdf5-library /absolute/path/to/libhdf5.so > write-back.json
```

Use a local project copy with the matching authored `Model.g01` and a completed
`HEC-RAS 7.0.2 October 2026` geometry HDF. The command regenerates 1D HTABs,
flow distribution and cross-section properties, and storage-area polygon areas
when present. It requires stored solver connectivity that matches the
compiled connectivity. The same component guards as `all` apply.

Supply a trusted HDF5 1.10 or later shared library for the CLI's architecture.
On Windows supply the absolute path to `hdf5.dll` with its runtime dependencies
available to the loader. The library is loaded only for this subcommand.

The writer preserves existing dataset objects, filters and attributes, and
allows row counts to change only within the existing chunked dataset's maximum
shape. It keeps a unique sibling `.pre-writeback.*.bak` and publishes a staged
sibling atomically after exact byte readback and untouched-dataset verification.
The JSON receipt records the file and dataset SHA-256 digests before and after.
It identifies native hard links that name the same written table.
Modification time is preserved by default. `--new-mtime` leaves the updated time.


## Geometry scope

The engine computes the 2D flow-area property tables (including mixed Storage Area + 2D geometries without 1D river reaches); the 1D cross-section tables of 1D-only HEC-RAS 7.0.2 geometries together with their storage areas, lateral structures, SA/SA weir connections, qualified pump stations and compiled solver connectivity (workstream S2); and HEC-RAS 7.0.2 pipe-network tables. `stage1`, `stage4` and `all` refuse a geometry that holds any other component, before they write anything. `inspect` reports the components and refuses nothing. Pump stations outside qualified 7.0.2 pipe and 1D-only geometries, 1D bridges, culverts, inline structures requiring a separate rating family, SA connections with rating families, storage-area association tables, and mixed 1D/2D river geometry require native preprocessing. Maintainer decision of 2026-11-29: the refusal stays until each component is proven equivalent to native HEC-RAS, and is lifted one component at a time.

- **What is counted.** Authored records, not groups. Each component's count is the row count of its table in the geometry HDF. When the HDF has no such table, the records of the plain-text `.g##` beside it are counted (`<name>.g##` for `<name>.g##.hdf`, and for a renamed copy such as `<name>.g##.oracle.hdf`). A table with zero rows, or a group without its `Attributes` table, is a placeholder and counts zero. Pipe networks are not written to the plain text, so they are read from the HDF only.

  | Component id | Geometry HDF (rows) | Plain text (records) |
  |---|---|---|
  | `river-reaches` | `Geometry/River Centerlines/Attributes` | `River Reach=` |
  | `cross-sections` | `Geometry/Cross Sections/Attributes` | `Type RM Length L Ch R = 1` |
  | `junctions` | `Geometry/Junctions/Attributes` | `Junct Name=` |
  | `bridges` | `Geometry/Structures/Attributes`, `Type` `Bridge` | `Type RM Length L Ch R = 3` |
  | `culverts` | same, `Culvert` | `= 2` |
  | `multiple-openings` | same, `Multiple Opening` | `= 4` |
  | `inline-structures` (**qualified** for 1D-only 7.0.2 inline weirs and gated spillways without a separate rating family) | same, `Inline` | `= 5` |
  | `lateral-structures` (**qualified** in a 1D-only 7.0.2 geometry) | same, `Lateral` | `= 6` |
  | `sa-connections` (**qualified** in a 1D-only 7.0.2 geometry or mixed SA + 2D geometry without 1D rivers; culvert, `Use RC Family`, and bridge connections refused except for the verified single storage-to-2D weir layout) | same, `Connection` with a storage area as `US SA/2D` or `DS SA/2D` | `Connection=` with such a `Connection Up SA=` / `Connection Dn SA=` |
  | `2d-connections` (**qualified**) | same, `Connection` with a 2D flow area on both sides | `Connection=` with 2D flow areas on both sides |
  | `other-structures` | same, any other `Type` | any other type code |
  | `storage-areas` (**qualified** in a 1D-only 7.0.2 geometry with cross sections, or a mixed SA + 2D geometry without 1D rivers; association tables refused) | `Geometry/Storage Areas/Attributes` | `Storage Area=` without `Storage Area Is2D=-1` |
  | `pipe-networks` (**qualified, 7.0.2 only**) | `Geometry/Pipe Networks/Attributes` | (not in the text) |
  | `pipe-conduits` (**qualified, 7.0.2 only**) | `Geometry/Pipe Conduits/Attributes` | (not in the text) |
  | `pipe-nodes` (**qualified, 7.0.2 only**) | `Geometry/Pipe Nodes/Attributes` | (not in the text) |
  | `pump-stations` (**qualified** in a 7.0.2 geometry with pipe conduits) | `Geometry/Pump Stations/Attributes` | `Pump Station=` |

  The paths were read from HEC-RAS example projects extracted with RAS Commander's `RasExamples.extract_project`: Balde Eagle Creek, Bridge Hydraulics, Culvert Hydraulics, Example 5 - Multiple Openings, Inline Structure with Gated Spillways, Storage Area Hydraulic Connection, Pumping Station, Example 23 - Urban Modeling, BaldEagleCrkMulti2D, Muncie and Davis (HEC-RAS 6.2 to 7.0.1 geometry HDFs). The 2D flow areas named on each side of a connection are those of `Geometry/2D Flow Areas`.
- **Qualified: 2D/2D connections.** A connection whose both sides are 2D flow areas (between two areas, or inside one, such as the Bald Eagle g09 dam), in weir or bridge-opening mode, is in scope. Its line is a mesh breakline, the native 2D tables do not depend on the structure, and the engine is bitwise on every validated model that has them: Scott AFB (37), regional-watershed Vermilion (615), BLE A2 (2), Bald Eagle g02, g03, g09 and g11 ([validation record](validation.md)). The connection's own tables come from other native writers and are kept as stored by `stage1`, `stage4` and `all`. Ras.exe writes `Default Weir Connectivity` when it converts the text geometry. For a 2D bridge, RAS Mapper writes the six `2DBR *` tables at geometry completion and RasGeomPreprocess the family of curves (`Property Tables/<area>, <bridge>`). `ras-preprocess structures <g.hdf> [--compare-to native.g.hdf] [--out DIR]` regenerates the six `2DBR *` tables and `Default Weir Connectivity` (face points and stations, in Ras.exe's x87 extended-precision arithmetic) and compares them with native. `scripts/structures_2d/write_back.py` writes the bundle into a new geometry HDF. All six `2DBR` tables are bitwise on BaldEagleCrkMulti2D p05, and `Default Weir Connectivity` is bitwise on every Bald Eagle fixture (p01, p03, p04, p05, p18) and on the 2D side of both Muncie laterals. The family of curves and the river side of lateral structures are refused (workstream S1). Breaklines, refinement regions and boundary-condition lines are 2D-area features and are not counted.

  To rebuild only the culvert endpoint-cell tables of a 7.0.2 geometry, run
  `ras-preprocess structures <g.hdf> --culvert-cells --out DIR`, then
  `python scripts/structures_2d/write_back.py DIR <new.g.hdf>`. Use
  `--compare-to <native.g.hdf>` to compare both datasets and refuse a bundle
  if either differs. This operation requires two 2D endpoints and one
  explicitly digitized, two-point barrel per group. It supports circular
  and elliptical barrels without culvert momentum on weir/culvert
  connections without gate groups, rating curves or connectivity overrides.
  Each endpoint must lie strictly inside one real cell. The writer copies
  the input geometry and replaces the two tables in the copy.

- **Qualified: pipe networks, conduits and nodes, HEC-RAS 7.0.2 only.** Maintainer decision of 2026-11-30: pipe networks are a new HEC-RAS feature whose stored layout changes between releases, so the engine supports them for HEC-RAS 7.0.2 only. A geometry with any pipe network, conduit or node must carry the root `File Version` `HEC-RAS 7.0.2 October 2026`. Any other label is refused by `stage1`, `stage4`, `all` and `pipes` with reason `pipe-network-file-version`, and `--allow-unqualified-component` does not lift that refusal. The reader also refuses the pre-7.0.2 drop-inlet and flap-gate attribute layout, which 7.0.2 migrates when it writes the geometry. Re-save or convert such a project in HEC-RAS 7.0.2 first. On every 7.0.2 fixture of two independent networks (Davis, six variants; BeaverLake, stock and a shape variant), each regenerated pipe dataset and each pipe dataset after write-back is bitwise equal to native 7.0.2. The one exception is a pinned 1-ULP (5.7e-14 ft) display-ring station on one Davis variant ([validation record](validation.md#p1-pipe-networks)). Since 2026-12-01 pump stations inside a 7.0.2 pipe geometry are qualified too (bitwise on 20 pump fixtures of both networks), so Davis runs without an override. A pump station in any other geometry is still refused.

  ```text
  ras-preprocess: refused: Davis.g02.hdf: the geometry has a pipe network (1 pipe networks [pipe-networks] (Geometry/Pipe Networks/Attributes); ...) but its File Version is "HEC-RAS 6.7 Beta 5 Development". This engine supports pipe networks for HEC-RAS 7.0.2 only ("HEC-RAS 7.0.2 October 2026"). Re-save or convert the project in HEC-RAS 7.0.2 first, for example by running its geometry preprocessor in 7.0.2 through RAS Commander (nothing was written)
  ```
- **Qualified: 1D rivers in 1D-only HEC-RAS 7.0.2 geometries.** `river-reaches`, `cross-sections` and `junctions` are in scope when the root `File Version` is `HEC-RAS 7.0.2 October 2026` and the geometry has no 2D flow areas. Otherwise they are refused like the other components, and the message says why. `all` computes the 1D tables before writing anything. It refuses the whole geometry (reason `1d-tables-refused`) when any section, cell, junction or slice section is refused, for example a junction whose endpoint order is unknown because the plain-text geometry is missing. Permanent and nonpermanent ineffective-flow blocks, the auxiliary HTAB rows and split reach cells of inline structures, banks on vertical end walls, closed lids and pilot channels are computed; partial lids, lid soffits touching the ground and some obstruction layouts are refused. Bridges, culverts and multiple openings require native preprocessing.
- **Qualified: inline weirs and gated spillways in the same 1D-only HEC-RAS 7.0.2 scope.** `all --out` and `xs-htab --out` include the auxiliary HTAB row, split reach cells and the structure node in the 1D bundle. Gate operations use the authored inputs during the native solver run. Inline structures with culverts, HTAB overrides or rating families require native preprocessing. See [native inline examples](validation.md#inline-weirs-and-gated-spillways).
- **Qualified: storage areas, lateral structures and SA/SA connections in the same 1D-only HEC-RAS 7.0.2 scope** (workstream S2, beside cross sections only). `all` and `xs-htab --out` compute the storage-area `Polygon Area` and the compiled solver connectivity (`Node Info`, `NODE2ICS`, `IBC_CON`, `Reach Connections`, `Skyline`, `NSAC`, `NSACON`) with the 1D bundle; every computed dataset is bitwise on the 26 S2 and D1 fixtures, and HEC-RAS 7.0.2 computes LatMultXS and Levee Breaching from the written files with results identical to native. SA/SA connections with a rating family (culverts), storage-area association tables and pump stations in 1D geometry are refused before anything is written (workstream S2).
- **Qualified: mixed Storage Area + 2D geometries** (HEC-RAS 7.0.1 and 7.0.2, issue #2: 2D flow areas with `storage-areas` and `sa-connections`, without 1D river reaches, cross sections, junctions, or lateral structures). `all` computes the 2D flow-area tables (Stages 1–4) and `Geometry/Storage Areas/Polygon Area` (emitted in `manifest.json`'s `geometry_datasets` for `scripts/hdf_writeback.py` and compared bitwise under `--compare`), keeping authored `Volume Elevation` curves, `Default Weir Connectivity`, and `GeomPreprocess` as stored. Storage-area association subgroups (`Geometry/Storage Areas/<subgroup>`), unsupported storage-area `Mode` values (outside `Elev Vol RC` and `Area x Depth`), and SA connections with culverts, `Use RC Family` rating families, or unsupported modes are refused before anything is written (`reason: "sa-2d-refused"`). A single 7.0.2 storage-to-2D weir is accepted with the family flag, a bitwise default single-box-culvert barrel, or both when retained native products confirm an unrated connection. See the [validation scope](validation.md#storage-connection-and-internal-2d-bridge-rating-families).
- **The refusal.** Exit code 3 (1 is any other error, 2 a usage error). One line on stderr names the file and every refused component with its count, id and source, and says to preprocess the geometry with native HEC-RAS:

  ```text
  ras-preprocess: refused: Muncie.g02.hdf: the geometry has components this engine is not qualified to preprocess: 1 1D river reaches [river-reaches] (Geometry/River Centerlines/Attributes); 61 1D cross sections [cross-sections] (Geometry/Cross Sections/Attributes); 2 lateral structures [lateral-structures] (Geometry/Structures/Attributes Type=Lateral). The engine computes 2D flow-area tables, the 1D tables (cross sections, storage areas, lateral structures, SA/SA connections) of 1D-only HEC-RAS 7.0.2 geometry and HEC-RAS 7.0.2 pipe networks with their pump stations; preprocess this geometry with native HEC-RAS (nothing was written). 1D river components are refused here because the File Version is "HEC-RAS 7.0.1 June 2026": the engine reproduces 1D cross-section tables for HEC-RAS 7.0.2 only ("HEC-RAS 7.0.2 October 2026")
  ```

  The JSON report is printed on stdout and written to `--report`: `"status": "refused"`, `command`, `geometry`, `file_version`, `version_warning`, `components` and `"refused": {"reason": "unqualified-geometry-components", "message": ..., "components": [{"id", "label", "count", "source": "hdf"|"text", "location"}]}`. No output file or bundle directory is created. `--require-supported-version` is checked first.
- **Every report records the scope.** `inspect`, `stage1`, `stage4` and `all` reports, and the `all --out` `manifest.json`, carry `components` (every component found, qualified ones included), `qualified_components` (the ids in `scope::QUALIFIED`; the 1D ids are qualified only in 1D-only 7.0.2 geometry and `pump-stations` in qualified 7.0.2 pipe or 1D-only geometry), `refused` (`null` when in scope; `inspect` shows the record it would refuse with) and `unqualified_components_allowed`.
- **`--allow-unqualified-component <ID>`** (global; repeatable or comma-separated; `all` for every unqualified component). Validation only: the engine processes the 2D tables of such a geometry instead of refusing it, prints a warning naming the components, and lists them in `unqualified_components_allowed`. It still writes no table for those components; native HEC-RAS must preprocess them. When the flag is absent, `RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS` is read instead, so that the regression scripts (`scripts/residuals_m/regress.py`, `scripts/terrain_mods_l/collect.py`, `scripts/validation_sweep.py` and the like) can still validate the 2D tables of the mixed controlled cases, for example `set RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS=all`. RAS Commander removes this variable from the engine's environment, and passes the flag only from its equivalence harness.
- **Lifting a component.** Add it to `QUALIFIED` in `crates/ras-preprocess-cli/src/scope.rs` with the evidence that native output is reproduced, and update this table and the [validation record](validation.md).

## HEC-RAS version compatibility

The engine reproduces HEC-RAS 7.0.1 and 7.0.2 geometry preprocessing, including their known unfixed defects, by default, with one exception: where 7.0.2 fixed a 7.0.1 defect, the engine follows 7.0.2. Native 7.0.2 writes the same 2D geometry tables as 7.0.1 on every qualified model, except for the ground-line system rule below (workstream U, workstream V). [HEC-RAS 6.6 Legacy Model Support](validation.md#hec-ras-66-legacy-model-support) covers qualified 2D flow areas on completed native geometries. On modified terrain `all --out` requires exact stored Stage 3 and 4 products. Use `all --compare` without `--out` for diagnostics. The 6.6 bundle omits intermediate profiles while `stage1` can still export them separately.

- **Ground-line systems follow HEC-RAS 7.0.2; there is no 7.0.1 mode.** For a ground-line terrain-modification layer whose `System Name` field joins two or more features into one system, every feature of the layer obstructs the Stage 1 face profiles, as native 7.0.2 does.
  - Native 7.0.1 skipped the features after the first multi-member system in Stage 1 (it still drew them into the cell tables in Stage 4). This is a 7.0.1 defect, fixed in 7.0.2. HEC's HEC-RAS 7.0.2 Release Notes (Resolved Issues) list it as "Line Terrain Modifications Not Applying Profile In Multiple Systems": "Line" type modifications sometimes did not apply the correct profile when cutting a profile from a profile line or for face property tables, when the "System Name" column is used ([native-defects.md](native-defects.md), V-1).
  - The engine is bitwise against native 7.0.2 on all 7 controlled cases with such systems (l1, l1b, l1bt, l1t, l2, l2t, l3t), in every 2D table it compares (l1 and l1t since workstream W, which supports their rotated ellipses). On those cases it differs from native 7.0.1 output exactly on the faces the defect affected. A geometry without a multi-member system is not affected: native 7.0.1 and 7.0.2 agree there, and so does the engine. This covers every qualified real model: Scott AFB, Upper Guadalupe 3, regional-watershed ELC and Cummins 10 m have no `System Name` field.
  - A `--target-ras-version` option existed briefly (commits `ccca8b3`, `059d1d9`) and was removed by maintainer decision; the evidence it produced is kept as history in workstream V.
- **The notice.** When the fix changes the result for the geometry being processed, that is, when some ground-line layer has a feature that 7.0.1 would have skipped, `stage1` and `all` print one notice to stderr. It names the affected layers and links HEC's 7.0.2 Resolved Issues page:

  ```text
  ras-preprocess: notice: This geometry has line terrain modifications grouped by System Name. The ras-commander preprocessing engine includes HEC-RAS 7.0.2's fix for "Line Terrain Modifications Not Applying Profile In Multiple Systems" (HEC-RAS 7.0.2 Release Notes, Resolved Issues): HEC-RAS 7.0.1 sometimes did not apply the correct profile to cut profile lines and face property tables when the System Name column is used. Results match HEC-RAS 7.0.2 and can differ from HEC-RAS 7.0.1 output for the affected layers. Affected layers: <names>. https://www.hec.usace.army.mil/confluence/rasdocs/rasrn/7.0.2/resolved-issues
  ```

  The JSON report records it as `"notices": [{"id": "hecras-7.0.1-groundline-system-name", "message": ..., "url": ..., "layers": [...]}]`, and the `all --out` bundle's `manifest.json` repeats the array. `notices` is always present in the `stage1`, `stage4` and `all` reports and in the manifest, as `[]` when nothing fired. Stage 4 is not affected by the fix, so `stage4` never fires it. The issue has no anchor or page of its own on HEC's site (checked 2026-11-29); the link is the version-pinned 7.0.2 Resolved Issues page, where it is a row of the "Major Issues" table.
- **Native defects: the standing rule** (maintainer, 2026-11-29). A defect that HEC has fixed is always followed, with a notice when the fix changes the result (V-1 above). An unfixed defect observed in local-disk HEC-RAS is copied by default, so that the output matches native HEC-RAS, and each such defect has its own opt-in correction flag. See [native-defects.md](native-defects.md).
- **Opt-in departures from local-disk HEC-RAS behaviour** (each off by default; [native-defects.md](native-defects.md)):

  | Flag | Defect | Subcommands | `corrections` id |
  |---|---|---|---|
  | `--correct-rotated-ellipse-crossings` | W-1, rotated-ellipse face crossings (Stage 1) | `stage1`, `all` | `hecras-rotated-ellipse-face-crossings` (`layers`) |
  | `--correct-composite-mask` | D-4, Composite LC cell mask never cleared (Stage 2) | `all` | `hecras-composite-mask-stale` (`areas`) |
  | `--hecras-network-share-mfn-drop` | D-5, approximate the Multiple Face Mann n override drop observed on a network share (Stage 2) | `all` | `hecras-network-share-face-mann-drop` (`areas`) |
  | `--correct-green-ampt-optional` | D-2, Green-Ampt `Residual Soil Water Content` and `Pore Size Distribution Index` treated as mandatory (Stage 2; native fails and writes no tables) | `all` | `hecras-green-ampt-optional-mandatory` (`areas`) |

  The engine records each changed result on stderr, in `corrections` and in the HDF attribute `ras-commander Corrections`. For D-4 and D-5, it compares Stage 2 products against the default rule to identify changed areas.
- **D-5 and project location.** The default applies `LCMann Table` base overrides in the Multiple Face Mann n polyline pass, following local-disk HEC-RAS. `--hecras-network-share-mfn-drop` drops the overrides when calibration and land-cover class counts differ. This approximates the archived Mapper share result. It cannot reproduce the drop observed from the native geometry preprocessor on H: with matching counts. MFN areas with mismatched counts trigger the `hecras-network-share-mfn-overrides` notice. The former `--correct-face-mann-overrides` remains a hidden no-op. See the producer-location audit.
- **D-4 and the worker count.** HEC-RAS's own Composite LC values depend on cell order, on RAS Mapper's worker-thread count and on the host's processor count. HEC-RAS never clears a thread's cell mask, and .NET `Parallel.For` decides which thread processes which cells.
  - The engine reproduces that schedule: 1,000-cell blocks, ranges of ⌊blocks / processors⌋ blocks, one worker per pool thread plus the calling thread.
  - `--hecras-workers` (default 1, as RAS Commander's native recompute uses) and `--hecras-processors` (default 8) give the HEC-RAS run to reproduce.
  - The rule equals every native run measured: 7.0.1 at limits 1–8 and 16, and 7.0.2 at limits 1–8, 10, 12 and 16, on Bald Eagle `clc`, g01 and g02 with Composite LC, on one 8-CPU host. So any worker count is accepted. The notice still says HEC-RAS's own values may differ for another geometry or host.
  - When an area uses Composite LC and D-4 is not corrected, `all` prints this notice and records it in `notices` (id `hecras-composite-mask-worker-dependent`, with `areas`, `hecras_workers` and `hecras_processors`):

  ```text
  ras-preprocess: notice: This geometry uses Composite LC Manning's n. HEC-RAS's own composite Manning's n and land-cover parameter values for it depend on the cell order, on the number of worker threads RAS Mapper uses and on the host's processor count, because HEC-RAS never clears its per-thread cell mask (defect D-4, unfixed in HEC-RAS 7.0.1 and 7.0.2). These results reproduce HEC-RAS run with 1 worker thread (--hecras-workers) on a host with 8 logical processors (--hecras-processors), following the .NET parallel loop's division of the cells among threads. That rule matched every native run measured (1 to 8, 12 and 16 workers on an 8-processor host, on three Bald Eagle geometries), so HEC-RAS's own values for another geometry or host may differ. Use --correct-composite-mask for values that do not depend on cell order, worker count or host. Affected 2D areas: <names>.
  ```
- **`--correct-rotated-ellipse-crossings`** (on `stage1` and `all`, the subcommands that run Stage 1; default off). It corrects defect W-1, unfixed in 7.0.1 and 7.0.2: for a rotated non-circular ellipse, native projects the crossing point it found in the ellipse's rotated frame onto the unrotated face, so a face's Stage 1 interval is that of the ellipse rotated a second time about its centre (for a 30 degree, 30 × 10 ft ellipse the stations land about 1.57 ft inside the true chord at each end, and faces the ellipse does not reach can get an interval). With the flag, Stage 1 uses the true crossings of the face with the ellipse; circles and unrotated ellipses are unchanged. When the flag is on, the run:
  - prints one line on stderr, saying whether the correction changed any face;
  - records `"corrections": [{"id": "hecras-rotated-ellipse-face-crossings", "name": "rotated-ellipse face crossings", "layers": [...]}]` in the JSON report and in `manifest.json`, listing the layers whose face intervals changed. `corrections` is always present in the `stage1` and `all` reports and in the manifest, as `[]` when no correction changed anything (always so without a flag);
  - marks written HDF files with the root attribute `ras-commander Corrections` (the `;`-separated ids), **only when a correction changed something**: `stage1 --out` writes it, and `scripts/hdf_writeback.py` writes it into the geometry HDF from a manifest whose `corrections` is not empty. A file without the attribute is native-equivalent output.
- **The check.** Every subcommand (`inspect`, `stage1`, `stage4`, `all`) reads the root `File Version` attribute of the input geometry HDF. The supported labels are `HEC-RAS 6.6 September 2024` (qualified 2D), `HEC-RAS 7.0.1 June 2026` and `HEC-RAS 7.0.2 October 2026`. HEC-RAS 6.4.x and earlier are always refused. For any other label the engine prints one warning to stderr naming the file and its `File Version`, then runs normally. A missing or empty `File Version` is treated the same way.
- **What the warning means.** The products are what native HEC-RAS 7.0.2 would compute for that geometry (and 7.0.1 too, except where the notice above applies). Native preprocessing in another version can produce different tables, because algorithms, defaults and defect behavior change between releases. The warning does not mean the run failed or that the products are wrong.
- **Machine-readable record.** The JSON report on stdout (and the `--report` file) carries `file_version` (the stored label, or `null`), `version_warning` (the warning text, or `null` for a supported label), `notices` and `corrections`. The `all --out` bundle's `manifest.json` repeats all four fields, and the `stage1`/`stage4` result files embed the report.
- **`--require-supported-version`.** With this flag (before or after the subcommand), an unsupported or missing `File Version` is an error: the command exits non-zero before it writes any output or report. `--require-701` is accepted as a hidden alias.
- **The label is not proof of the last preprocessor.** `File Version` records the HEC-RAS version that created, or last fully rewrote, the geometry HDF. A RAS Mapper property-table recompute does not update it, in 7.0.1 or in 7.0.2. For example, the Upper Guadalupe 3 oracle (`ble-ug3/src/UG3.g01.L.oracle.hdf`) holds HEC-RAS 7.0.1 Mapper tables but is still labelled `HEC-RAS 6.3.1 September 2022`, and tables recomputed by 7.0.2 in a 7.0.1-labelled file stay labelled `HEC-RAS 7.0.1 June 2026`. Only the plan-compute geometry writer stamps its own version. The check follows the stored label. A 6.3.1-labelled file therefore requires a full native conversion before use, even after a newer Mapper recompute.
- **Before production use,** prove equivalence on your own model: run the RAS Commander side-by-side harness (`GeomPreprocessor.validate_rust_equivalence`), which compares the engine's products with native HEC-RAS preprocessing of the same geometry. Do this for each model and HEC-RAS version you intend to use, whether or not the warning appears.

## Data locations

### Fixture-backed tests

For a validation run, set `RAS_PREPROCESS_REQUIRE_FIXTURES=1` before
`cargo test --workspace --release`. Each test fails at its first missing
fixture selected for that test. Keep the setting unset for fixture-free
development. Run with `-- --show-output` and count lines beginning with
`FIXTURE_SKIP ` to measure missing-fixture events in the permissive run.
An explicit fixture-selection filter excludes cases from that count.

The Stage 3 dumps (`ras-preprocess-core` tests `native_parity` and
`long_faces`) are read from the ignored `working/stage3-face-table-fixture`
folder of the checkout. A new worktree has no such folder: copy it from the
main checkout (a local work folder),
or set `RAS_PREPROCESS_STAGE3_FIXTURE` to one dump. The 1D fixtures default to
a local work folder (`RAS_PREPROCESS_XS_FIXTURES`), the
7.0.2 pipe fixtures to a local work folder
(`RAS_PREPROCESS_PIPE_FIXTURES`). A strict run rewrites the tracked parity
reports under `evidence/stage1-parity` and `evidence/stage2-parity`; restore
them (`git checkout -- evidence`) unless the run is meant to refresh them.


- **Native oracle copies.** The HEC-RAS 7.0.1 oracle cases of workstream J live under `FAST_PREPROCESS_ORACLE_ROOT` (default a local work folder, the NAS copy moved from a local work folder on 2026-11-28). The Rust tests (shared helper `test-support/oracle_root.rs`) and the scripts (`scripts/data_roots.py`) read it, and skip a test cleanly when a file is absent. `RAS_PREPROCESS_RESIDUALS_ROOT` is still accepted when the new variable is unset.
- **The oracle root is read-only.** Never run HEC-RAS or write into it: HEC-RAS-active trees must be on a local disk. `scripts/validation_sweep.py run` stages a case into its local `VALIDATION_ROOT\m\<case>` first. The internal BLE native tooling, `closure_t/s1_case.py`, `closure_t/s2_case.py` and `endmc_p/chipvar.py` refuse a work folder on a network share (`data_roots.require_local`). `FAST_PREPROCESS_LOCAL_ROOT` (default a local work folder) is the local scratch root.
- **Benchmark copies must be re-staged before the next benchmark.** a local work folder, `staged\cummins1m` and `staged\tf` were deleted on 2026-11-28. Re-stage them on a local disk:
  - native Cummins 1 m workspace: the internal BLE native tooling stages it into a local work folder; its `prep` and `run --keep` steps rebuild the pristine and oracle HDFs. The TF, Bosque and BLE A3/A5 native workspaces were archived, SHA-256 verified, to the read-only oracle store on 2026-11-28; the same tooling re-stages them into a local work folder (TF from the organized BLE archive, Bosque and the BLE A-series from the archived `src`).
  - Rust benchmark fixtures: `python scripts/stage_local.py <g.hdf> <local-work-dir>`, with `<g.hdf>` the one-worker TF `g05` oracle (`*.g05.oracle-w1-1.hdf`) or the re-staged Cummins 1 m `Cummins2D.g01.oracle-w1-1.hdf`. The workstream I staged fixtures, with their `stage-manifest.json`, must be rebuilt or re-staged from the same sources if the temporary benchmark archive has been cleaned up.
  - Slurm (`scripts/slurm/stage.sh`) and a CLB host (`scripts/linux-cluster/`) jobs need their inputs rebuilt from the same sources.

The first target is a validated 2D mesh with a registered terrain. See [Geometry scope](#geometry-scope) for supported 7.0.2 pipe and 1D layouts and the refusal rules.

The project uses RAS Commander for native preprocessing and solver verification. [Citation guidance](https://rascommander.info/ras/cite/).
