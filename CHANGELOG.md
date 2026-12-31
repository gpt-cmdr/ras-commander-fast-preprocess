# Changelog

All notable changes to ras-commander-fast-preprocess are recorded here. The project follows
[Semantic Versioning](https://semver.org/); while the version is 0.x, any release may change
behaviour or the command-line interface.

## [Unreleased]

### Added

- The Windows programs in the zip and the wheel are signed by CLB Engineering Corporation.

## [0.3.1] - 2026-12-31

Experimental release; not for regulatory use.

### Added

- **HEC-RAS 6.6 2D geometry:** `build-hdf --target-ras-version 6.6` builds cold 6.6 2D geometry, and
  existing 6.6 geometry can be completed and checked. Forms that are not qualified for 6.6 are
  refused; see [known gaps](docs/known-gaps.md#hec-ras-66-legacy-model-support).
- **2D internal and external boundary condition line typing in `build-hdf`:**
  Classify 2D boundary condition lines against the 2D flow area perimeter as
  `Internal` or `External`, emit native `Internal Cells`, `Internal Faces`, and
  `External Faces` bindings (with CCW perimeter-station offset refinement), and
  refuse fail-closed on perimeter crossings, reflex-vertex contacts, perimeter
  or external face collisions on internal walks, and positive-length external
  face overlaps.
  Known limit: an internal inflow line within about one cell of the 2D perimeter snaps to a perimeter face and is refused (exit 3).
- **Automatic infiltration layer discovery and `--no-infiltration` in
  `build-hdf`:** Auto-discover a single infiltration layer from `.rasmap` via
  root HDF `LC Type` (ignoring plain `Soils` dependencies), emit a stderr
  notice and `infiltration_auto_discovered` receipt entry when selected
  automatically, support explicit `--no-infiltration` opt-out, and refuse
  fail-closed on missing, corrupt, or ambiguous classification layers.
- **Stale mesh and lock consistency checks in `build-hdf`:** Validate authored
  `Storage Area 2D Points` against mesh `Cell Points`, refuse contradictory
  duplicate `2D Locked=` entries, and accept older `fast-mesh 0.2.0` standalone
  envelopes carrying `Locked = 1` paired with unlocked authored text (`Locked =
  0`) when all other area attributes match identically.

### Changed

- `hdf5-reader` (and `hdf5-core`) moves from 0.12.1 to 0.13.1, the version
  ras-commander-fast-hdf 0.5.3 pins, so a build that holds both compiles one copy of the reader.
  The reader now uses `lru` 0.19, which removes `lru` 0.16.4 (RUSTSEC-2026-0253) from the graph.
  The 0.13.1 reader refuses malformed dataspaces, undersized or out-of-file contiguous and compact
  storage, and overlapping B-tree and symbol-table nodes. Preprocessed tables on the local
  HEC-RAS geometries are unchanged.

### Fixed

- `build-hdf` now anchors relative CLI paths (`--prj`, `--geom`, `--rasmap`,
  `--mesh-hdf`, `--out-hdf`) against the working directory so parent-relative
  (`../`) references in `.rasmap` and layer HDFs resolve reliably, and rebases
  relative `* Filename` bindings against `--out-hdf`'s parent directory when
  `.rasmap` and `--out-hdf` live in different folders. Before the file is published, each
  written binding is checked to resolve back to its source file from the output folder.
- Terrain modifications: a control-point layer whose points all sit within a tiny area no longer
  exhausts memory. The control-point quadtree stores only the bins that contain points. Results
  for ordinary layers do not change.

## [0.3.0] - 2026-12-21 (experimental)

Third public release — **experimental and not for regulatory use**.

RAS Commander and `ras-commander-fast-preprocess` are independent open source work. They are
not affiliated with, endorsed by, or supported by the U.S. Army Corps of Engineers Hydrologic
Engineering Center (HEC).

### Added

- **1D bridge hydraulics (HEC-RAS 7.0.2):** WSPRO low-flow solver with the FHWA/USGS tables,
  momentum and Yarnell alignment, high-flow pressure-weir and submergence handling, disconnected
  spans, widening pier caps, compound roof tables, end-wall wetting, bank, roughness and levee
  features, and floating debris. [docs/known-gaps.md](docs/known-gaps.md) and
  [docs/validation.md](docs/validation.md) record which layouts production admits; every other
  bridge layout stays refused fail-closed.
- **Mixed 1D/2D production write-back:** production `all` admits the completed HEC-RAS 7.0.2
  Bald Eagle `g08` C2 layout (US customary units: single reach and mesh, one inline structure,
  one storage area reached by two weir-only laterals, one sloped-deck energy bridge). At
  RS 103051, 161 of 162 full-HDF datasets match native bitwise; the remaining difference is
  documented and accepted in [docs/known-gaps.md](docs/known-gaps.md).
- Admission of the legacy horizontal Manning roughness sentinel.

### Fixed

- Culvert, cross-section, Stage 2, and pipe-network parity: data checks on the authored binary32
  values, obstruction crest crossings on the original terrain edges, raster map and TIFF NoData
  handling, composite land cover regions, conduit de-duplication, and pump cell extremes.

### Changed

- The published repository is a clean-room snapshot. Non-public validation cases carry generic
  labels in the documentation and tests (tests resolve stored fixture names through
  `test-support/fixture_policy.rs`), and internal evidence, oracle manifests, reports, and
  qualification tooling are no longer part of the published tree; the validation and
  equivalence records keep their summaries and SHA-256 fingerprints.
- The environment variable that points the fixture-backed HDF tests at the BLE model root is now
  `RAS_COMMANDER_BLE_ROOT`.
- Two logo PNGs and one land-cover GeoTIFF test fixture tile are losslessly re-encoded (decoded
  pixels unchanged).

### Refused scope (exit code 3, no files written)

All unqualified component classes remain refused before writing anything; see
[docs/known-gaps.md](docs/known-gaps.md) for the refused classes and the items deferred to a
later release.

## [0.2.0] - 2026-12-11 (experimental)

Second public release — **experimental and not for regulatory use**.

RAS Commander and `ras-commander-fast-preprocess` are independent open source work. They are
not affiliated with, endorsed by, or supported by the U.S. Army Corps of Engineers Hydrologic
Engineering Center (HEC).

### Added

- **Public equivalence record ([docs/equivalence.md](docs/equivalence.md)):** receipt-backed
  equivalence matrix for public HEC-RAS 7.0 examples, public USGS ScienceBase 1D models, and
  public 2D / SA+2D / pipe models, recording HEC-RAS version, equivalence tier (`bitwise` / `L2` /
  `refused` / `unmeasured`), reference core count, replay platform, and evidence SHA-256.
- **Qualified 1D bridges (standalone flat-soffit, HEC-RAS 7.0.2):** `all` and `write-back-1d` now
  admit standalone single-reach flat-soffit 1D bridges (one rectangular opening, flat broad-crested
  roadway, low-flow standard step, pressure-weir high flow `Use High Standard Step = 0`, Average
  Conveyance friction) with plan-fingerprint verification on write-back; all other bridge modes
  remain refused fail-closed (`bridge-htab` stays available in diagnostic comparison mode).
- **Qualified 1D culverts and SA/SA rating families (HEC-RAS 7.0.2):** admitted single-reach box
  culvert groups and ordered box + circular pipe groups at qualified chart/scale settings,
  broad-crested weir-only SA/SA rating families (single or multiple), single-box SA/SA culvert
  rating families, and single storage-to-2D weir rating families.
- **Qualified 1D inline structures and 1D pumps (HEC-RAS 7.0.2):** admitted inline weirs, gated
  spillways, and unrated inline culvert groups (including coincident vertical faces and
  shared-endpoint crest clipping), plus 1D pump stations (cross-section outlet with storage-area or
  same-reach cross-section inlet) and legacy horizontal roughness tables.
- **Expanded 1D cross-section and plan-geometry support (HEC-RAS 7.0.2):** admitted Mode 0 normal
  and Mode 1 multiple blocked obstructions (up to two non-overlapping or abutting blocks),
  out-of-order Manning breakpoints, Horton-Einstein composite channel roughness (`Composite Channel
  Slope = 5H:1V`), ungaged area lateral inflows with `--plan` selection, and the L40 simplified
  physical breach storage-area connection layout.
- **Mixed SA + 2D and mixed single-reach 1D/2D geometries:** admitted mixed Storage Area + 2D
  geometries (HEC-RAS 7.0.1 and 7.0.2, computing `Geometry/Storage Areas/Polygon Area` and
  qualified 7.0.2 storage-area Deficit & Constant, single-soils Green-Ampt, two-dependency SCS
  Curve Number, and Percent Impervious association tables) and qualified 7.0.2 mixed single-reach
  1D/2D geometries with weir-only laterals (`Muncie g02`/`g04`), plus `--mixed-river-replay`
  diagnostic comparison.
- **Guarded pure-Rust 1D write-back (`write-back-1d`):** writes qualified 1D cross-section,
  structure, culvert, bridge, and SA-connection rating tables directly into a staged 7.0.2 HDF
  copy via a prebuilt HDF5 shared library.
- **Carrier-free standalone geometry HDF builder (`build-hdf`):** builds standalone HEC-RAS 7.0.2
  `.g##.hdf` files without a native geometry carrier for qualified 2D, SA+2D (including gated
  storage outlets and ungated internal 2D weirs), structure-free/lateral/inline 1D reaches, and
  mixed single-reach 1D/2D geometries, validating `.mesh.hdf` envelopes, stamping source-mtime
  raster dates (`--local-tz`, `--timestamp`), preserving `.rasmap`-relative raster filenames, and
  recording `ras-commander Producer = "ras-preprocess build-hdf"`.
- **Phase 2 & Phase 3 2D terrain modifications and regions:** qualified polygon sub-forms,
  rectangles, triangles, piers, trees, singleton `SetIfHigher` cached `Encroachment Polygon` and
  native-free `Levee1` TINs, `--stitch-tin-type-id`, and Manning's n calibration-region write-back.
- **Explicit 2D culvert endpoint connectivity:** added `structures` support for rebuilding explicit
  7.0.2 2D culvert barrel endpoint cell tables.

### Changed

- `--plan` is now honoured consistently across `all`, `write-back-1d`, `xs-htab`, and `inspect` so
  a clean selected `.p##` plan is not falsely refused because of an unrelated sibling plan
  referencing the same `.g##.hdf`, while refused selected plans, mismatched plans, and
  HDF-embedded `UF` records remain fail-closed.
- Environment-variable overrides `RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS` and
  `RAS_PREPROCESS_D4_SCHEDULE` now emit structured notices (`env-allow-unqualified-components` and
  `env-d4-schedule-override`) to stderr, JSON reports, and `all --out` bundle manifests whenever
  active.
- Matched HEC-RAS 7.0.2 authored decimal conversion and added explicit reporting of the native
  long-face integration race (`L-1`, `hecras-long-face-integration-race`).
- Sanitized internal workstation hostnames, local drive paths, and cluster job IDs from the public
  repository and frozen-geometry ledger (`win702-a` / `win702-b` host labels, preserving all
  SHA-256 fingerprints and ledger keys).

### Fixed

- `build-hdf` now stamps root attribute `ras-commander Producer = "ras-preprocess build-hdf"` on
  every generated geometry, and `write-back-1d` (as well as `scripts/xs_tables/write_back.py`)
  refuses targets carrying that provenance marker and restricts the `Cell Value` column-2 `+inf`
  allowance strictly to reach-cell terminal rows (`start + count - 1` from `Cell Info`) matching
  native HEC-RAS 7.0.2 bytes, so a cold-chain `build-hdf` target or non-terminal row cannot mask a
  non-finite Rust value.
- `write-back-1d` now accepts qualified 1D storage-area connection rating families (`Type=Connection`,
  `Mode=Weir/Gate/Culverts`, `SA` to `SA`, `Use RC Family=1`, keyed on `Connection`) alongside 1D
  culverts under `Geometry/Structures/Property Tables/`, and preserves matching native `+inf`
  terminal surface-area values in column 2 of `Geometry/Cross Sections/Property Tables/Cell Value`.
- `plan_scope::plan_geometry_for_plan` now refuses plans carrying active `Unsteady Encroach`
  cards (`Unsteady Encroach Base Plan File=` / `Unsteady Encroach RS=`) with
  `1d-plan-geometry-refused`, and `qualified_bridges` no longer falsely refuses unencroached base
  plans whose `Encroach Param=-1` disables steady encroachments and carries no method-1 bridge
  node (while active `Encroach Param`, method-1 bridge nodes, and `Unsteady Encroach` cards
  remain refused).
- Restored stored cross-section left-wall perimeter order (`BeforeEdges`) to match native
  HEC-RAS 7.0.2 bitwise across cross-section and inline auxiliary tables.
- Cross sections with interior main-channel Manning's n breakpoints now apply HEC-RAS's composite
  channel roughness rule (`Composite Channel Slope = 5H:1V`, Horton-Einstein composite `n_c` when
  any main-channel roughness sub-interval has side slope strictly steeper than `5H:1V`), matching
  native HEC-RAS 7.0.2 bitwise on Rio Toro Negro (`TU05`, 103/103 full HDF) and Rio Grande de
  Manati (`MN01`/`MN02`).
- Retained receiving critical depth in culvert approach solves.

### Refused scope (exit code 3, no files written)

All unqualified component classes remain refused before writing anything; see
[docs/known-gaps.md](docs/known-gaps.md) and [docs/equivalence.md](docs/equivalence.md) for the
complete list of refused classes and items deferred to a later release (including non-flat /
momentum / Yarnell / WSPRO / stepped-pier 1D bridges, Fall River and West Fork culverts, multiple
openings, mixed 1D/2D geometries with bridges, Kalamazoo 8-face Manning's n tie-break, and
stored-mesh structure/weir recomputation).

## [0.1.0] - 2026-12-03 (experimental)

First public release — **experimental and not for regulatory use**.

RAS Commander and `ras-commander-fast-preprocess` are independent open source work. They are
not affiliated with, endorsed by, or supported by the U.S. Army Corps of Engineers Hydrologic
Engineering Center (HEC).

The engine reproduces native HEC-RAS geometry preprocessing for the qualified component
classes below and refuses every other class before writing anything (exit code `3` with a
structured JSON refusal); see [docs/known-gaps.md](docs/known-gaps.md).

### Qualified scope

- **2D flow areas (HEC-RAS 7.0.1 and 7.0.2):** face profiles (Stage 1), classification layers
  and Manning's n / infiltration / percent impervious (Stage 2), face property tables (Stage 3),
  and cell elevation-volume tables, minima, and surface areas (Stage 4), including terrain
  modifications with face crossings (polygons, ground-line channels/levees, multi-member
  ground-line systems following HEC-RAS 7.0.2, circles, and rotated ellipses).
- **2D/2D connections:** weir and bridge-opening modes (native tables kept as stored;
  `structures` regenerates `2DBR *` and `Default Weir Connectivity` tables for comparison and
  write-back).
- **1D-only HEC-RAS 7.0.2 geometry:** river reaches, cross sections (including closed lids and
  pilot channels), junctions, storage areas, lateral structures, and SA/SA connections without
  a rating family.
- **Pipe networks (HEC-RAS 7.0.2):** pipe networks, conduits, nodes, and pump stations inside
  7.0.2 pipe networks.

### Refused component classes (exit code 3, no files written)

- 1D bridges (`bridges`), 1D culverts (`culverts`), multiple openings (`multiple-openings`),
  inline structures (`inline-structures`), and other structure types (`other-structures`).
  Bridge and culvert subcommands (`bridge-htab`, `bridge-energy`, `culvert-htab`) are
  comparison diagnostics only and refuse production write-back unless an explicit validation
  override is passed.
- Mixed 1D/2D geometry, storage-area-only geometry without cross sections, SA/2D connections,
  SA/SA connections with a rating family, and 1D or pipe-network geometries outside
  HEC-RAS 7.0.2.
- Cross sections with partial lids or lid soffits touching ground, unqualified ineffective-flow
  obstruction layouts, and junctions without plain-text endpoint order.
- Unsupported terrain-modification layer types (`Encroachment Polygon`, `Levee1`, `Pier`,
  `Tree`, `Rectangle`, `Triangle`), shape-Z polygons, multi-part polygons with boundary
  elevations / shape Z / control points, and named ground-line systems whose layer has control
  points.

### Linux notes

- Linux `x86_64` binaries and `manylinux_2_28` Python wheels are built and tested on CLB
  self-hosted runners.
- On Linux, `ras-preprocess` produces byte-identical 2D bundles to Windows across tested
  models; 21 of 22 qualified 7.0.1/7.0.2 2D models match native HEC-RAS bitwise, with the sole
  exception differing only on 6 documented native-nondeterministic long faces (> 1,000 profile
  points).
- 1D table write-back currently uses Python (`h5py`) via `scripts/xs_tables/write_back.py` and
  is not yet pure Rust end to end.

### Packaging

- Published crate family on crates.io: `ras-commander-fast-preprocess` (umbrella), `-core`,
  `-cli` (binary `ras-preprocess`), `-hdf`, `-pipes`, `-stage4`, `-structures`, `-terrain`, and
  `-xs`.
- Binary wheel and source distribution on PyPI (`ras-commander-fast-preprocess`) installing
  the `ras-preprocess` command-line executable.
- MIT license (`Copyright (c) 2026 William M. Katzenmeyer`); `THIRD_PARTY_NOTICES` for
  dependencies.
- Pure-Rust GeoTIFF reads via `terrio` 0.11.0 (`geotiff` feature) and HDF5 reads via
  `hdf5-reader` `=0.12.1`.
- CI and release workflows run exclusively on CLB self-hosted runners (Windows and Linux).
