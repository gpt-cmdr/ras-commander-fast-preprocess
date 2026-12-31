# ras-commander-fast-preprocess

<p align="center"><img src="docs/images/logo/ras-commander-fast-preprocess_logo.svg" alt="RAS Commander Fast-Preprocess: Experimental Rust Geometry Preprocessor (Opt-In)" width="450"></p>

![status: experimental](https://img.shields.io/badge/status-experimental-orange)
![mode: opt-in only](https://img.shields.io/badge/mode-opt--in%20only-blue)
![license: MIT](https://img.shields.io/badge/license-MIT-green)

> **Experimental · Opt-In Only · Not for Regulatory Use.** This is a 0.x release of a HEC-RAS
> geometry preprocessor written in Rust. In [RAS Commander](https://rascommander.info/ras/native-engine/#preprocess-engine),
> native HEC-RAS stays the default and `fast-preprocess` is strictly **opt-in** per call. It
> reproduces native HEC-RAS output only for the component classes listed under
> [What is qualified](#what-is-qualified), and refuses everything else before writing output.
> Use the built-in side-by-side comparison harness (`GeomPreprocessor.validate_rust_equivalence()`
> and `ras-preprocess all --compare`; see [Verification](#verification-against-hec-ras)) to compare
> native HEC-RAS against `fast-preprocess` on your own model so you can decide whether its outputs
> are appropriate for your **research and non-regulatory** workflows. Floodplain studies, permits,
> and other regulatory work must use native HEC-RAS preprocessing.

`ras-preprocess` computes the hydraulic property tables that HEC-RAS writes into a geometry
HDF (`.g##.hdf`) when it preprocesses a geometry: 2D face profiles, classification layers,
face property tables and cell elevation-volume tables; 1D cross-section tables and solver
connectivity; and pipe-network tables. It reads the geometry, terrain and land-classification
data, never modifies its inputs, and writes a bundle of tables that the write-back scripts
copy into a new geometry HDF in the native layout. The engine is built for batch work at
scale, where many meshes need solver-ready tables under a shared CPU, memory and storage
budget, and it is the preprocessing engine behind
[RAS Commander](https://github.com/gpt-cmdr/ras-commander).

## What is qualified

"Qualified" means the component class is accepted by the scope guard without overrides and its
tables are verified bit for bit against native HEC-RAS on the compared models in scope (with any
known open residuals, native-nondeterminism caveats, or unrun/incomplete-archive models separated
explicitly). The [equivalence record](docs/equivalence.md) summarizes every public model and
receipt SHA, and the [validation record](docs/validation.md) records the detailed per-workstream
evidence.

| Component | HEC-RAS version | Evidence |
|---|---|---|
| Legacy 2D flow areas, all four stages, including retained 2D/2D connections and mixed storage + 2D | 6.6 | [Seven reference runs](docs/validation.md#hec-ras-66-legacy-model-support) matched every stored product. Modified terrain requires a native face and cell match before output. |
| 2D flow areas, all four stages, with qualified terrain modifications | 7.0.1 and 7.0.2 | **Scope-accepted on `main` (23 models, no overrides — 20 pure-2D/pipe accepted in the published `0.1.0` package + 3 mixed SA + 2D models `BaldEagle g01/g12/g13` added on `main` via `#5`, not yet in published `0.1.0`):** 19 models verified bitwise across all validated 2D tables (16 in published `0.1.0` plus `BaldEagle g01/g12/g13` on `main`, spanning USGS, FEMA BLE, regional-watershed, and HEC examples up to 1.52 million cells, including `TXB3 g01` and 7.0.2-converted `Davis g02`); 1 model bitwise on one native 7.0.1 run with a 1-face native N-2 tie difference on a second native run (`TXB2 g01`); 1 model with open residuals (`regional-watershed Vermilion`: 6 L-1 long faces in `Faces Area Elevation` where Rust matches delivered 6.4.1, and 5 centroids); plus 2 in-scope FEMA BLE geometries whose public archives omit the original terrain/modifications and are not part of the bitwise parity claim (`LBSG_505 g06`, where a diagnostic 3-TIFF mosaic matches `295,311/295,350` cell-volume curves with `--stitch-tin-type-id 175` — 39 vertical equal-hash seam cells remaining — and `663,778/663,778` Stage 1 faces with `--sort legacy`; `LBSG_504 g05`, not run). **Regional-watershed East Coastal g03** also qualifies with storage-area associations. See the [RM-03 validation](docs/validation.md#33-regional-watershed-east-coastal-rw-elc-g03). **Refused by the scope guard, compared only under `--allow-unqualified-component` (5 models on `main`; 9 in published `0.1.0`):** `BaldEagle g06/g08/g10` and `Muncie g02/g04` (contain unqualified 1D river reaches/structures; 2D tables bitwise, with 7.0.1 `Muncie g04` region `Internal Cells` within-bin row order differing). **Controlled cases:** 83 cases across 9 workstreams (see per-workstream breakdown below). |
| 2D/2D connections (weir and bridge-opening modes) | 7.0.1 and 7.0.2 | Native tables kept as stored; `2DBR *` and `Default Weir Connectivity` regenerated bitwise for comparison |
| Mixed Storage Area + 2D geometries | 7.0.1 and 7.0.2 | 2D tables and `Geometry/Storage Areas/Polygon Area` on Bald Eagle g01, g12 and g13. Also regenerates storage-area Deficit & Constant infiltration and percent impervious for [RM-03](docs/validation.md#33-regional-watershed-east-coastal-rw-elc-g03). Retains authored volume-elevation curves and stored connection products. |
| 1D-only geometry: river reaches, cross sections, junctions, storage areas, lateral structures, SA/SA connections without a rating family, and qualified pump stations | 7.0.2 | Every computed dataset bitwise on the 1D fixtures; HEC-RAS 7.0.2 computes plans from the written tables |
| 1D-only inline weirs and gated spillways without separate rating families | 7.0.2 | Auxiliary cross-section HTAB rows, split reach cells and solver connectivity match the [native inline examples](docs/validation.md#inline-weirs-and-gated-spillways) |
| Pipe networks, conduits, nodes and their pump stations | 7.0.2 | Bitwise on two independent networks (Davis, BeaverLake) and 20 pump fixtures |

**Per-workstream note on the 83 controlled 2D cases** (full details in
[docs/validation.md §1.2](docs/validation.md#12-controlled-cases); cases built on Muncie g02/g04
run under `--allow-unqualified-component` because those base geometries contain unqualified 1D
river/lateral components; `Bald Eagle g01` is now scope-accepted under mixed SA + 2D):

- **B (7 cases, Bald Eagle g09, qualified):** Stage 2 land-cover, MFN, Composite LC, and infiltration fixtures (bitwise; local-disk D-5 default).
- **J (2 cases, Bald Eagle g01 & g09, qualified):** Composite LC + MFN variants (bitwise; `be-g01-clcmfn` accepted without overrides via `#5`).
- **K (27 cases, Muncie g02 [override] & Bald Eagle g09 [qualified]):** Terrain modifications inside cells (bitwise; 20 in regression suite, 7 at K binary).
- **L (23 cases, Muncie g02 [override]):** 7 controlled face-crossing modifications + 16 transplanted real layers (bitwise; 7.0.2 for ground-line systems).
- **O (8 cases, Muncie g02 [override] & Bald Eagle g09 [qualified]):** Spatial-index ordering cases (bitwise).
- **P / R / S (8 cases, Muncie [override]):** Levee/polygon control-point cases (bitwise except native N-1 nondeterminism in `q_1100_after`).
- **T (2 cases, Bald Eagle g11 & g09, qualified):** Two-area roughness region on g11 (2D tables bitwise; region bins match in order and membership, with within-bin row order differing in 7.0.1); 120 ft coarse land cover `lc120` on g09 (bitwise with D-8).
- **W (3 cases, Muncie g02 [override]):** Rotated ellipses (`w_rot`, `w_edge`, `w_multi`, 7.0.2; bitwise).
- **R2 (3 cases, Bald Eagle g02 & g09 [qualified], Muncie g04 [override]):** `be-g02-clc` (bitwise across 1–16 workers), Muncie g04 7.0.2 regions (8/8 bitwise in both native 7.0.2 repeats, R2-1), and `be701-ga-starter` (D-2 default refusal + opt-in correction).

## HEC-RAS 6.6 Legacy Model Support

Use `build-hdf --target-ras-version 6.6` to build an English-unit geometry from authored
text, a validated mesh-only handoff and the associated terrain and classification layers.
The output carries `HEC-RAS 6.6 September 2024`. The default target remains 7.0.2.

```text
ras-preprocess build-hdf --target-ras-version 6.6 --prj Model.prj --geom Model.g01 --rasmap Model.rasmap --mesh-hdf Model.g01.mesh.hdf --out-hdf Model.g01.hdf
```

For an existing 6.6 geometry, use `ras-preprocess all Model.g01.hdf --require-supported-version --compare`.
Add `--out tables` to prepare a bundle for `scripts/hdf_writeback.py` on a staged copy.
The 6.6 writer computes intermediate face profiles in memory and omits them from the file.
Their direct comparison reports `not-stored`. Modified terrain requires exact agreement
with stored native face and cell tables before publication.

[Qualification and mesh preparation](docs/validation.md#hec-ras-66-legacy-model-support)
cover four cold builds, including the perimeter reader needed for Bald Eagle. Existing
geometry replay covers additional regional models. The [limits](docs/known-gaps.md#hec-ras-66-legacy-model-support)
include 1D river networks, pipes, unqualified connection layouts and modified terrain on a
new mesh. Geometry files labelled 6.4.1, 6.3 or earlier remain refused.

## What is refused

A geometry that holds any other component is refused **before anything is written**:
`stage1`, `stage4` and `all` exit with code 3, print one line naming each component and its
count, and record a `refused` object in the JSON report. Preprocess such a geometry with
native HEC-RAS. Refused classes include 1D bridges, culverts, multiple openings, inline
structures with separate rating families, mixed 1D/2D geometry, and 1D components or pipe networks in a geometry that is not
labelled HEC-RAS 7.0.2. [docs/known-gaps.md](docs/known-gaps.md) lists every refused class and
the reason.

Where native HEC-RAS 7.0.1 or 7.0.2 has an unfixed defect, the engine reproduces it by default
so that its output matches native, and offers an opt-in correction flag that records itself in
the report and the output files ([docs/native-defects.md](docs/native-defects.md)).

## Install

Install the published wheel from PyPI (bundles the `ras-preprocess` binary for Windows `x86_64` and Linux `x86_64`):

```text
pip install ras-commander-fast-preprocess
```

The PyPI wheel ships the `ras-preprocess` executable only (no Python dependencies or helper scripts).
To drive write-back through Python, either use RAS Commander (`GeomPreprocessor.compute_rust_experimental` /
`validate_rust_equivalence`), or clone this repository for `scripts/stage_local.py` and
`scripts/hdf_writeback.py` and install `h5py` (`pip install h5py`).

Or install the CLI from crates.io / build from source with Rust 1.90 or later:

```text
cargo install ras-commander-fast-preprocess-cli
# or from a local checkout:
cargo build --release -p ras-commander-fast-preprocess-cli
```

When built from source, the binary is `target/release/ras-preprocess` (`ras-preprocess.exe` on Windows). Prebuilt Windows and Linux binaries are also attached to each GitHub release. After 0.3.1 the Windows program is signed: Windows names the publisher **CLB Engineering Corporation**, and can still warn about a new version until enough people have used it. The workspace builds on `x86_64-pc-windows-msvc` and `x86_64-unknown-linux-gnu`, and both builds write identical tables.

## Build a standalone geometry HDF

For qualified HEC-RAS 7.0.2 geometries with a 2D flow area, pass the authored
files and a mesh-only handoff.

```text
ras-preprocess build-hdf --prj Project.prj --geom Project.g01 --rasmap Project.rasmap --mesh-hdf Project.g01.mesh.hdf --out-hdf Project.g01.hdf
```

Choose a declared Mapper layer by name or filename with `--terrain` or
`--land-cover` when automatic selection is ambiguous. When `--infiltration` and
`--no-infiltration` are both omitted, `build-hdf` automatically selects the
single infiltration layer declared in the project `.rasmap` even if this
specific geometry does not use it (emitting a stderr notice and recording
`infiltration_auto_discovered` in the JSON receipt); pass `--infiltration` to
select one explicitly, `--no-infiltration` to omit infiltration, and explicit
flags for other optional classification layers (`--percent-impervious`,
`--sediment-bed`, `--soil`). The command checks the authored geometry and mesh
before computing, then creates the destination without replacing an existing
file.

Terrain and land-cover file dates use the bound source files' modification
times. The writer stores UTC on `/Geometry` and local time on each flow area.
Flow-area dates use the time zone's rules at the source modification instant.
Pass `--local-tz America/New_York` to select a zone, or omit it to use the host
zone. The JSON receipt records the resolved IANA name as `local_tz`. Preserve
source modification times when copying inputs for a replay. HEC-RAS Mapper
writes local dates when saving associations and can retain prior geometry-wide
dates when rebuilding only flow-area property tables. The UTC convention
reproduces archived UTC dates from the original source mtimes.

Connection and lateral weir edit dates are capped at the authored geometry
file's modification time, converted with the selected zone's current offset.
For controlled comparisons, `--timestamp` overrides generated metadata dates,
including the terrain and land-cover file dates.

For a qualified structure-free 1D reach in English units, pass the project and
the authored geometry with GIS cut lines and explicit cross-section hydraulic
table grids. This path generates the banks, edges, and interpolation surfaces
from authored coordinates without a mesh handoff or raster layers. A straight
reach with one sharp-crested Hager lateral weir discharging to an unmodeled
outlet also qualifies, as does the single-reach layout with one broad-crested
gated inline weir. See the [carrier-free validation record](docs/validation.md#carrier-free-geometry-hdf)
for the authored geometry requirements.

```text
ras-preprocess build-hdf --prj Project.prj --geom Project.g01 --out-hdf Project.g01.hdf
```

The 1D path can read the projection from a raster-free RAS Mapper project. If a
projection is supplied, it must use US survey feet. `--mesh-hdf` and `--rasmap`
are required for 2D geometries. Scope refusals return exit code 3 with
`"wrote": false` and leave the destination absent.

The 2D command form also supports a single English-unit reach connected to one
flow area by qualified lateral weirs. Supply authored GIS cut lines, explicit
hydraulic table grids, and a Mapper projection in US survey feet. The writer
generates the river bank lines, edge lines, and interpolation surfaces from
the authored geometry.

See the [carrier-free validation record](docs/validation.md#carrier-free-geometry-hdf)
for tested layouts and [known gaps](docs/known-gaps.md#carrier-free-geometry-hdf-scope)
for refusals.

## Run

```text
ras-preprocess inspect <model>.g01.hdf
ras-preprocess all     <model>.g01.hdf --out <bundle_dir> [--compare] [--threads 6]
python scripts/hdf_writeback.py <staged copy>.g01.hdf <bundle_dir>
```

- `inspect` reports the geometry's components and whether the engine would refuse it.
- `all` runs every stage in one process and writes a write-back bundle. With `--compare` it
  also reports, per stage and dataset, whether its tables equal the native tables already
  stored in the input.
- `--threads N`: on an 8+ core host, **`--threads 6`** is typically the best single-job balance
  of speed and efficiency across the six standard 2D BLE models (`11.9×–30.6×` faster than
  native HEC-RAS 7.0.1 at `6T`, or `24.1×–30.6×` excluding Stage 2–heavy `txb3_g01`, while
  retaining `61%–77%` parallel efficiency and capturing `82%–93%` of 8-thread speed; separately,
  modification-heavy `ug3` captures `96%`). Use **`--threads 4`** for concurrent multi-model
  batches, small (`< 50k`-cell) models, or modification/region-heavy models (typical guidance,
  not universal; use fewer threads on smaller hosts). See the
  [2026-12-04 EST / 2026-12-05 UTC thread-scaling & peak-memory benchmark](docs/benchmarks/2026-12-04-thread-scaling.md).
- `pipes`, `structures` and `xs-htab` compute and compare the pipe-network, 2D-structure and
  1D tables on their own.
- Stage the model on a local disk first; `scripts/stage_local.py` copies a geometry and every
  file its preprocessing reads. `hdf_writeback.py` writes the bundle into that staged copy in
  place, after a full backup, and restores the backup on any failure.

For a completed 7.0.2 1D-only geometry, `write-back-1d` replaces existing HTAB datasets
in a staged copy and prints a JSON receipt. It loads a prebuilt HDF5 shared library at runtime.
[docs/usage.md](docs/usage.md) documents every
subcommand, flag, report field and environment variable.

## Verification against HEC-RAS

The engine is verified by comparing its tables with the tables native HEC-RAS writes for the
same geometry:

1. Native HEC-RAS (6.6 for legacy 2D, 7.0.1 or 7.0.2) preprocesses a public model, and the resulting geometry
   HDF is retained as a fixture.
2. `ras-preprocess all --compare` (and the `pipes`, `structures` and `xs-htab` comparisons)
   recomputes every table from the geometry's inputs and compares it with the stored native
   table, element by element, at the bit level.
3. For the 1D and pipe paths, the written tables are loaded back into HEC-RAS and plans are
   computed from them, to check that the solver accepts them and gives the native results.

The fixture-backed test suite runs these comparisons:
`RAS_PREPROCESS_REQUIRE_FIXTURES=1 cargo test --workspace --release`. Without the variable,
tests whose fixtures are absent skip themselves. [docs/validation.md](docs/validation.md) is
the record of every comparison; the [coverage gaps](docs/validation.md#8-coverage-gaps) list
what has not been compared.

To check your own model, compare the engine with a native preprocessing run of the same
geometry, for example with RAS Commander's side-by-side harness
(`GeomPreprocessor.validate_rust_equivalence`), for each model and HEC-RAS version you use.

## Documentation

- [Documentation site](https://rascommander.info/fastpreprocess/) (published from `docs/`): overview, usage, qualification records, known gaps, and benchmarks.
- [RAS Commander user guide](https://rascommander.info/ras/user-guide/experimental-rust-geometry-preprocessing/): Python API, opt-in controls, and `GeomPreprocessor.validate_rust_equivalence()`.
- [Usage](docs/usage.md): subcommands, scope rules, version handling, reports and data locations.
- [Equivalence record](docs/equivalence.md): public-model equivalence ledger (HEC-RAS version, tier, reference core count, replay platform, evidence SHA-256).
- [Thread-scaling & peak-memory benchmark (2026-12-04 EST / 2026-12-05 UTC)](docs/benchmarks/2026-12-04-thread-scaling.md): 1–8 thread scaling, per-stage breakdown, peak RAM, and model-set notes across 10 public models.
- [Known gaps](docs/known-gaps.md): refused classes, unproven deferred items, and why.
- [Validation record](docs/validation.md) and [native defects](docs/native-defects.md).
- [Specification](docs/specification.md).
- [Changelog](CHANGELOG.md), [contributing](CONTRIBUTING.md), [security](SECURITY.md).

## License and acknowledgments

MIT; see [LICENSE](LICENSE). Third-party components and their licenses are listed in
[THIRD_PARTY_NOTICES](THIRD_PARTY_NOTICES).

HEC-RAS is developed by the U.S. Army Corps of Engineers Hydrologic Engineering Center (HEC).
ras-commander-fast-preprocess is an independent open-source project; it is not affiliated
with, endorsed by or supported by HEC or USACE. If you use it in published work, please cite
RAS Commander: <https://rascommander.info/ras/cite/>.
