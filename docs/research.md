# Research and observations

## Existing HDF evidence

The [full inventory](../evidence/geometry-hdf-inventory.csv) records 9,095 object or attribute observations across 18 geometry files. Twelve comparisons have byte-identical authored geometry text. The archived compute workflows establish what changed across each run, while an isolated Mapper-table capture is needed for definitive writer attribution. CSV dataset hashes reflect decoded values, with a JSON representation for object-backed types. Oracle JSON manifests restrict numeric and fixed-layout data to its decoded storage bits.

| Family | Observed evidence and implementation implication |
|---|---|
| Mesh | Topology arrays contain cell, face and vertex coordinates and indexes, oriented incidence, normals, lengths and bent perimeter geometry. Some already exist in pre-run HDFs. Bind to the target mesh and preserve native geometry through table computation. |
| Core 2D cells | Cells Center Manning's n, Cells Minimum Elevation, Cells Surface Area, Cells Volume Elevation Info and Values. Packed volume values carry elevation and volume. Ghost cells can have zero-length curves. |
| Core 2D faces | Faces Area Elevation Info and Values, Faces Low Elevation Centroid and Faces Minimum Elevation. Face values carry elevation, area, wetted perimeter and Manning's n. |
| Newer-build products | FacePoints Elevation appeared in 7.0 and 7.0.1. Faces Profile Info and Values carry packed station and elevation, observed in 7.0.1. |
| Features | BC lines attach to external faces and internal cells/faces as applicable. Reference lines have internal cells/faces and terrain profiles. Reference points have observed geometry records with writer attribution open. Manning regions have external face, internal cell and internal face attachments. |
| Classifications | Cell and face classifications for infiltration, percent impervious and sediment bed material. Observed SCS products comprise Curve Number, Abstraction Ratio and Minimum Infiltration Rate. Deficit and Constant and Green-Ampt field declarations are in the Commander contract. Exact newer composite and porosity schemas remain open. |
| Other solver and geometry products | GeomPreprocess contains Node Info, NODE2ICS, IBC_CON, Reach Connections, Skyline, Storage Areas, XSEC Properties and Property Tables (Hyd Property Tables in an older fixture). Cross Sections contains Property Tables and Flow Distribution. Structure tables include Info, Values, and optional 2D Flow Fraction and 2D Vel. Davis also refreshed pipe cell/face properties, face shapes, inlets, and pump outlet cell links. These observations help define the boundary around supported 2D work. |
| File and cache metadata | Property tables and layer dates, land-cover, connection and override hashes, complete-geometry markers, file type, version, projection and units. Both archived Davis 7.0.1 variants have matching dataset hashes and different whole-file SHA-256. The archive comparison found six time-attribute differences across 2D areas and pipes. |

The public HEC manuals describe the [2D hydraulics](https://www.hec.usace.army.mil/confluence/rasdocs/r2dum/7.0/development-of-a-2d-or-combined-1d-2d-model/creating-hydraulic-property-tables-for-2d-flow-areas), [terrain raster support](https://www.hec.usace.army.mil/confluence/rasdocs/rmum/latest/terrain-layer), [1D preprocessing](https://www.hec.usace.army.mil/confluence/rasdocs/cwmsdocs/rasum/7.0/geometric-preprocessor-148603482.html) and [pipe mesh generation](https://www.hec.usace.army.mil/confluence/rasdocs/rasum/latest/pipe-networks/pipe-network-geometry). The evidence supports GDAL's role in raster handling. Native CPU/I/O traces are needed to determine its share of runtime.

## Native concurrency options

RAS Commander reference source is revision d80e45ace108d4e0eae7e6250cd8de6a9794f127. Local pre-existing working-tree edits were present in that checkout. Relevant inspected paths are ras_commander/geom/GeomPreprocessor.py, ras_commander/_native_worker_environment.py, ras_commander/RasMap.py and ras_commander/_landcover_native.py.

- GeomPreprocessor.run_geometry_preprocessor accepts native_worker_threads for geometry-only runs. The default is 1. A positive value sets both .NET worker-pool min and max using COMPlus_ThreadPool_ForceMinWorkerThreads and COMPlus_ThreadPool_ForceMaxWorkerThreads. None inherits the caller environment. These controls can bound an existing managed parallel loop. Raising them cannot create a parallel loop in a serial hydraulic kernel.
- RasMap.recompute_property_tables is the closest existing isolated property-table entry point. Its modern worker explicitly launches with worker_environment(1). Changing the full geometry-only setting does not change this route. The current qualified route documented in Commander is 6.6. A benchmark-specific worker option would require its own integration and validation.
- RasGeomPreprocess is separately visible in retained native receipts. The East Galveston geometry executable receipt measured about 0.89 s on an already-prepared temp HDF. The historical full native precompute took about 450 s and included other lifecycle and input preparation work. Neither figure isolates the terrain-to-table kernel. Treat launcher, Mapper properties, solver geometry preparation, and event processing as distinct timings.
- Process-level concurrency across independent watersheds can raise regional throughput even if a single hydraulic worker is serial. Use separate working copies, bounded process pools, shared read-only terrain sources and no concurrent HDF writes. A file may contain linked areas or shared attachments. In-model partitioning is experimental until identity and solver parity are demonstrated.
- Avoid patching vendor executables or shipping vendor assemblies. Native acceleration uses existing supported RAS Commander entry points or a reviewed extension of their controls.

## Terrain and mesh reuse

The inspected fast-map checkout is revision 47804a941481e11f782ff1c2269cfb51209ccdeb. Its private upstream and shared API should be verified when the dependency is pinned. Candidate reuse points are:

- src/terrain.rs — NativeTerrain, block windows, decoded block access, nodata classification, CRS and cache statistics.
- src/cache.rs — shared byte-budgeted tile cache.
- src/effective_terrain.rs — registered sources, stitch TIN data, grid alignment, source composition and quantization.
- src/terrain_mods.rs — modification schemas, validation and ground-line, polygon and ellipse application.

Compare sampled elevations and masks against native preprocessing before reusing whole-grid mapping behavior. In particular, point sampling at pixel boundaries, retained tile history, source priority, modification intersections and intermediate quantization can matter. A bounded sampling adaptor may be more appropriate than generating one giant effective-terrain raster. If an interface extraction is needed, keep shared behavior in a common Rust layer. Terrio should provide generic raster/window operations. HEC-RAS numeric and format rules belong to the RAS core.

ras-agent documents a geometry-first RAS Commander build for HEC-RAS 6.6. Fast-mesh is currently research infrastructure and has documented mesh export work outstanding. Keep the integration compatible with the existing Commander mesh route. See [ras-agent](https://github.com/gheistand/ras-agent) and [fast-mesh](https://github.com/gpt-cmdr/ras-commander-fast-mesh).

## Fresh Mapper replays

On disposable project copies, the public RasMap.recompute_property_tables route completed and verified the bundled native HDF5 runtime. The worker default was one managed worker. Each run started from its corresponding archived geometry and preserved the authored geometry text and declared dependencies by content. These are Mapper recomputations on existing compiled meshes. Native solver assembly and cross-worker parity are later gates.

- **Weise 6.6.** Three replays took approximately 2.48–3.25 seconds including worker startup on the research workstation. All captured dataset records agree across the three runs. Whole-file SHA-256 differs. Compared with the archived HDF, 132 rows in the face area table differ in each of elevation, area, and perimeter. Manning's n is bitwise unchanged. Five values in Faces Low Elevation Centroid differ. All other tracked records match the archive. Keep the fresh stage output as its own baseline. The cause of the archive difference remains unassigned. [Run receipts](../evidence/weise-66-mapper-stage.json) and [stage manifest](../oracles/weise-66-mapper.json).
- **Ether Hollow 7.0.1.** The single replay matched all tracked dataset records from the archive. Native timing reported 0.63 s for face profiles, 0.01 s for Manning's n, 0.97 s for face tables, 2.91 s for cell tables, and 4.69 s for the 2D total. The Commander call took 6.70 s including worker startup. This case uses the configured default Manning value. Filesystem cache state and CPU saturation were uncontrolled. [Run receipt](../evidence/ether-hollow-701-mapper-stage.json) and [stage manifest](../oracles/ether-hollow-701-mapper.json).

- **Cummins eBFE 7.0.1.** The 191,810-cell replay matched every tracked dataset record from the archived build, while the whole-file SHA-256 changed. HEC-RAS reported 13.07 s for face profiles, 0.58 s for Manning's n, 6.41 s for face tables, 76.07 s for cell tables, and 96.32 s for the 2D total. The Commander call took 100.55 s. Cell tables account for about 79% of the reported 2D time on this fixture. The timers combine numerical work and any I/O within each phase, so they do not attribute time to GDAL. [Run receipt](../evidence/cummins-ebfe-701-mapper-stage.json) and [stage manifest](../oracles/cummins-ebfe-701-mapper.json).

These observations identify existing native phase markers for instrumentation and support a focused worker-limit experiment on the same fixture. They provide no speedup measurement.

## Fast-map modification readiness

Fast-map's terrain modification implementation is parked pending base mosaic and unsupported-form parity. Its qualification reports that 0 of 11 runnable real modified terrains were pixel-identical to Mapper as a whole. Several supported modification rules matched independently, while source-mosaic discrepancies and unsupported forms remain. Reuse the tested tile and modification building blocks, inventory the geometry terrain inputs, and qualify modified terrain against native preprocess samples. Until then use the established native route for those assets. Base terrain comparisons and modification comparisons should diagnose separate mismatches.

The [native worker sweep](native-worker-sweep.md) measured a roughly 10% reduction on a paired Cummins replay at four workers and found a long-profile face-table repeatability failure even at a one-worker cap.
