# ras-commander-fast-preprocess

> **Experimental. Not for regulatory use.** This is a 0.x release of a HEC-RAS geometry
> preprocessor written in Rust. It reproduces native HEC-RAS output only for the component
> classes listed under [What is qualified](#what-is-qualified), and refuses everything else.
> Check every model you use it on against native HEC-RAS
> ([Verification](#verification-against-hec-ras)). Floodplain studies, permits and other
> regulatory work must use native HEC-RAS preprocessing.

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

"Qualified" means the engine's tables are equal, bit for bit, to the tables native HEC-RAS
writes for the same geometry, on every validated model that has the component. The
[validation record](docs/validation.md) lists each case, its source model and result.

| Component | HEC-RAS version | Evidence |
|---|---|---|
| 2D flow areas, all four stages, with terrain modifications | 7.0.1 and 7.0.2 | Bitwise on 25 real and example models (USGS, FEMA eBFE, LWI and HEC example projects, up to 1.5 million cells) and 83 controlled cases |
| 2D/2D connections (weir and bridge-opening modes) | 7.0.1 and 7.0.2 | Native tables kept as stored; `2DBR *` and `Default Weir Connectivity` regenerated bitwise for comparison |
| Mixed Storage Area + 2D geometries (storage areas and SA/2D or SA/SA weir/gate/linear-routing connections without rating families or storage-area associations) | 7.0.1 and 7.0.2 | 2D tables (Stages 1–4) and `Geometry/Storage Areas/Polygon Area` bitwise on Bald Eagle g01, g12, and g13 in both 7.0.1 and 7.0.2 (plus LWI ELC 2D tables); authored curves, `Default Weir Connectivity`, and `GeomPreprocess` kept as stored |
| 1D-only geometry: river reaches, cross sections, junctions, storage areas, lateral structures, SA/SA connections without a rating family | 7.0.2 | Every computed dataset bitwise on the 1D fixtures; HEC-RAS 7.0.2 computes plans from the written tables |
| Pipe networks, conduits, nodes and their pump stations | 7.0.2 | Bitwise on two independent networks (Davis, BeaverLake) and 20 pump fixtures |

## What is refused

A geometry that holds any other component is refused **before anything is written**:
`stage1`, `stage4` and `all` exit with code 3, print one line naming each component and its
count, and record a `refused` object in the JSON report. Preprocess such a geometry with
native HEC-RAS. Refused classes include 1D bridges, culverts, multiple openings, inline
structures, mixed 1D/2D geometry, and 1D components or pipe networks in a geometry that is not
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

When built from source, the binary is `target/release/ras-preprocess` (`ras-preprocess.exe` on Windows). Prebuilt Windows and Linux binaries are also attached to each GitHub release. The workspace builds on `x86_64-pc-windows-msvc` and `x86_64-unknown-linux-gnu`, and both builds write identical tables.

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
  of speed and efficiency across the six standard 2D eBFE models (`11.9×–30.6×` faster than
  native HEC-RAS 7.0.1 at `6T`, or `24.1×–30.6×` excluding Stage 2–heavy `dmf3_g01`, while
  retaining `61%–77%` parallel efficiency and capturing `82%–93%` of 8-thread speed; separately,
  modification-heavy `upgu3` captures `96%`). Use **`--threads 4`** for concurrent multi-model
  batches, small (`< 50k`-cell) models, or modification/region-heavy models (typical guidance,
  not universal; use fewer threads on smaller hosts). See the
  [2026-12-04 EST / 2026-12-05 UTC thread-scaling & peak-memory benchmark](docs/benchmarks/2026-12-04-thread-scaling.md).
- `pipes`, `structures` and `xs-htab` compute and compare the pipe-network, 2D-structure and
  1D tables on their own.
- Stage the model on a local disk first; `scripts/stage_local.py` copies a geometry and every
  file its preprocessing reads. `hdf_writeback.py` writes the bundle into that staged copy in
  place, after a full backup, and restores the backup on any failure.

The write-back scripts are Python (h5py). [docs/usage.md](docs/usage.md) documents every
subcommand, flag, report field and environment variable.

## Verification against HEC-RAS

The engine is verified by comparing its tables with the tables native HEC-RAS writes for the
same geometry:

1. Native HEC-RAS (7.0.1 or 7.0.2) preprocesses a public model, and the resulting geometry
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

- [Usage](docs/usage.md): subcommands, scope rules, version handling, reports and data locations.
- [Thread-scaling & peak-memory benchmark (2026-12-04 EST / 2026-12-05 UTC)](docs/benchmarks/2026-12-04-thread-scaling.md): 1–8 thread scaling, per-stage breakdown, peak RAM, and model-set notes across 10 public models.
- [Known gaps](docs/known-gaps.md): refused classes and why.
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
