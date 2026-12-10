# Changelog

All notable changes to ras-commander-fast-preprocess are recorded here. The project follows
[Semantic Versioning](https://semver.org/); while the version is 0.x, any release may change
behaviour or the command-line interface.

## [Unreleased]

### Fixed

- `build-hdf` now stamps root attribute `ras-commander Producer = "ras-preprocess build-hdf"` on
  every generated geometry, and `write-back-1d` (as well as `scripts/xs_tables/write_back.py`)
  refuses targets carrying that provenance marker and restricts the `Cell Value` column-2 `+inf`
  allowance strictly to reach-cell terminal rows (`start + count - 1` from `Cell Info`) matching
  native HEC-RAS 7.0.2 bytes, so a cold-chain `build-hdf` target or non-terminal row cannot mask a
  non-finite Rust value.
- Environment-variable overrides `RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS` and
  `RAS_PREPROCESS_D4_SCHEDULE` now emit structured notices (`env-allow-unqualified-components` and
  `env-d4-schedule-override`) to stderr, JSON reports, and `all --out` bundle manifests whenever
  active, so environment overrides cannot silently alter admission or Stage 2 Composite LC results.
- `write-back-1d` now accepts qualified 1D storage-area connection rating families (`Type=Connection`,
  `Mode=Weir/Gate/Culverts`, `SA` to `SA`, `Use RC Family=1`, keyed on `Connection`) alongside 1D
  culverts under `Geometry/Structures/Property Tables/`, and preserves matching native `+inf`
  terminal surface-area values in column 2 of `Geometry/Cross Sections/Property Tables/Cell Value`
  (matching `scripts/xs_tables/write_back.py`). This unblocks `write-back-1d` on `Beaver_LS_SAConn`,
  `Manning'snCalibra`, `PumpRule`, and `OrleansEx`.
- `plan_scope::plan_geometry_for_plan` now refuses plans carrying active `Unsteady Encroach`
  cards (`Unsteady Encroach Base Plan File=` / `Unsteady Encroach RS=`) with
  `1d-plan-geometry-refused`, and `qualified_bridges` no longer falsely refuses unencroached base
  plans whose `Encroach Param=-1` disables steady encroachments and carries no method-1 bridge
  node (while active `Encroach Param`, method-1 bridge nodes, and `Unsteady Encroach` cards
  remain refused).
- Cross sections with interior main-channel Manning's n breakpoints now apply HEC-RAS's composite
  channel roughness rule (`Composite Channel Slope = 5H:1V`, Horton-Einstein composite `n_c` when
  any main-channel roughness sub-interval has side slope strictly steeper than `5H:1V`), matching
  native HEC-RAS 7.0.2 bitwise on Rio Toro Negro (`TU05`, 103/103 full HDF) and Rio Grande de
  Manati (`MN01`/`MN02`) and lifting the temporary `xs-equal-roughness-channel-break` refusal.
- `plan_scope::plan_geometry_for_plan` now honours `--plan` across `all`, `write-back-1d`,
  `xs-htab`, and `inspect` so a clean selected `.p##` plan is no longer refused because of an
  unrelated sibling plan referencing the same `.g##.hdf`, while refused selected plans, mismatched
  plans, and HDF-embedded `UF` records remain fail-closed.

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
