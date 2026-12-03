# Native 2D oracle catalog

These manifests freeze existing native HEC-RAS outputs and their retained inputs. All files are external. The repository contains only metadata and hashes. Use archived manifests to catch schema and payload changes. Stage-isolated captures are identified in the research notes. The producer-location audit records where the native runs took place and distinguishes production from archive storage.

| ID | HEC-RAS build | Cells with volume curves | Faces | Purpose |
|---|---|---:|---:|---|
| [weise-66](weise-66.json) | 6.6 | 2,702 | 5,599 | Small SI flume with walls, land cover/calibration and bed material. |
| [weise-701](weise-701.json) | 7.0.1 | 2,702 | 5,599 | Version-specific face profiles and point elevations. Root units say SI while some table attributes say ft. Preserve this discrepancy in evidence and resolve it before using it as an SI numerical benchmark. |
| [ether-hollow-701](ether-hollow-701.json) | 7.0.1 | 10,201 | 20,797 | Steep terrain and a simple registered terrain path. The archive came from a debris-flow model. Compare geometry products independently of forcing and solver settings. |
| [bald-eagle-701](bald-eagle-701.json) | 7.0.1 | 18,066 | 37,594 | Terrain priority, land cover, reference features, SCS infiltration and imperviousness. Use the isolated 2D area for the property-table research even if plan integration takes a different route. |
| [cummins-ebfe-701](cummins-ebfe-701.json) | 7.0.1 | 191,810 | 429,628 | Greenfield 2D geometry for eBFE HUC8 12090301, with SI terrain, breaklines and provisional NLCD 2021 roughness. Geometry preprocessing only. |

The Cummins oracle is a derived 2D build in the eBFE workspace. The available Rabbs Creek HDF inspected from the delivered archive is a 1D geometry. The greenfield reference covers the intended ras-agent workload without taking a dependency on those 1D assets. The final Cummins build uses 895 breaklines, 200 m background and 75 m near-breakline spacing, 10 m hydraulic terrain, EPSG:26914 and NAVD88 metres. Its development roughness and placeholder imperviousness carry no calibration or forcing qualification. The build and geometry QA receipts are fingerprinted in the manifest.

## Locate the frozen inputs

Use the configured eBFE or RAS Commander root for each locator. Preserve the original layout so manifest dependency paths stay valid. These locators describe retained files from the initial research session. Other hosts can use exact read-only copies of the same files.

| ID | Root | Relative geometry path |
|---|---|---|
| weise-66 | RAS Commander | example_projects/Weise_2D/Weise.g08.hdf |
| weise-701 | RAS Commander | working/ras-native-engine-integration/fixtures-20261022-remaining-native/weise_701_si_5min_v3/Weise.g08.hdf |
| ether-hollow-701 | RAS Commander | working/ras-native-engine-integration/fixtures-20261022-remaining-native/ether_hollow_701_created_5min/EtherHollow.g01.hdf |
| bald-eagle-701 | RAS Commander | working/ras-native-engine-integration/fixtures-20261022-followup-native/bald_eagle_701_observed_computed/BaldEagleDamBrk.g09.hdf |
| cummins-ebfe-701 | RAS_COMMANDER_EBFE_ROOT | 12090301/runs/low_detail_20261106/Cummins2D.g01.hdf |

## Verify a retained copy

Use Python 3.11+ with [requirements.txt](../requirements.txt). Example:

    python scripts/oracle.py path/to/Weise.g08.hdf --verify oracles/weise-66.json

The verifier checks full HDF SHA-256, authored geometry when present, listed dependencies, dataset shape/type/bit hashes, attributes, packed ranges and cell and face counts. Full-file hashes identify retained artifacts. They are not the acceptance rule for a newly computed result. A new capture uses the same script with --capture and explicit --dependency paths relative to the HDF folder. Stage oracles additionally require a native run receipt, input snapshot, solver build identity, relevant cache attributes and repeatability evidence.

For a delivered large eBFE follow-on, East Galveston Bay HUC8 12040202 has archived 6.6 qualification history at 1,133,288 cells. Its approximately 10.7 GB [public FEMA package](https://ebfedata.s3.amazonaws.com/12040202_EastGalvestonBay/12040202_Models.zip) is an opt-in scale candidate. It requires frozen original and geometry-only stage artifacts before adding it as an oracle.

## Fresh Mapper replay locations

The repository's ignored working directory retains the recomputed HDFs and their inputs. Use the same verifier as above with the stage manifest.

- [weise-66-mapper](weise-66-mapper.json) is the retained repeat 2 at working/weise-66-mapper-2/Weise.g08.hdf.
- [ether-hollow-701-mapper](ether-hollow-701-mapper.json) is the retained replay at working/ether-hollow-701-mapper-1/EtherHollow.g01.hdf.
- [cummins-ebfe-701-mapper](cummins-ebfe-701-mapper.json) is the retained eBFE replay at working/cummins-ebfe-701-mapper-1/Cummins2D.g01.hdf.

## Gap sweep and qualification archives

The gap-sweep HDFs and run receipts are under a local work folder. The workstream U qualification cases are under a local work folder. Both archives record their local producer locations in `MOVED_FROM.txt` and include a size and SHA-256 manifest.

## Stage 2 fixtures (Bald Eagle 7.0.1 variants)

`scripts/stage2_fixtures.py` authors these variants of the frozen `bald-eagle-701` inputs (geometry g09, area `BaldEagleCr`, 18,066 real and 1,531 virtual cells, 37,594 faces). Every edit and every HEC-RAS run goes through RAS Commander APIs. `prep` sets the flags with `GeomStorage.set_2d_flow_area_settings` and, for infiltration variants, authors a layer with `RasMap.add_infiltration_layer` and associates it with `RasMap.associate_geometry_layers`. HEC-RAS then writes the geometry (`GeomPreprocessor.run_geometry_preprocessor`) so that the flags reach the HDF. Each `run<k>` is a fresh copy of the prep files replayed with `RasMap.recompute_property_tables`.

| Variant | Flags and layer | Manifest | Produced on | Retained root |
|---|---|---|---|---|
| `base` | none; SCS infiltration, percent impervious | [bald-eagle-701-base-mapper](bald-eagle-701-base-mapper.json) | H: share | H: `fixtures` |
| `clc` | Composite LC | [bald-eagle-701-clc-mapper](bald-eagle-701-clc-mapper.json) | H: share | H: `fixtures` |
| `mfn` | Multiple Face Mann n | [bald-eagle-701-mfn-mapper](bald-eagle-701-mfn-mapper.json) | H: share | H: `fixtures` |
| `both` (historical) | MFN + CLC, 21-row calibration input, base overrides dropped | [7.0.1 Mapper share archive](bald-eagle-701-both-mapper.json) | H: share | H: `fixtures` |
| `both-local-701` | Same 21-row input, base overrides applied | [7.0.1 Mapper local](bald-eagle-701-both-mapper-local.json) | I: local | H: `fixtures-local` |
| `both-local-702` | Same 21-row input, base overrides applied | [7.0.2 Mapper local](bald-eagle-702-both-mapper-local.json) | I: local | H: `fixtures-local` |
| `dc` | Deficit & Constant infiltration | [bald-eagle-701-dc-mapper](bald-eagle-701-dc-mapper.json) | I: local | H: `fixtures-i` |
| `ga-full` | Green-Ampt, unset optional parameters filled through `HdfInfiltration.set_infiltration_sidecar_parameters` | [bald-eagle-701-ga-full-mapper](bald-eagle-701-ga-full-mapper.json) | I: local | H: `fixtures-i` |
| `ga-full-clc` | Green-Ampt as above + Composite LC | [bald-eagle-701-ga-full-clc-mapper](bald-eagle-701-ga-full-clc-mapper.json) | D: local | H: `fixtures-d` |

The Rust tests read a local work folder, `fixtures`, `fixtures-i` and `fixtures-d`. The `fixtures-i` and `fixtures-d` folders contain verified copies from I: and D:. The earlier H: `dc` and `ga` folders contain prep artifacts only. Archives are read-only inputs. For authoring, set `RAS_STAGE2_FIXTURE_ROOT` to a local path, or use the script's local default. The script rejects network destinations for both `prep` and `run`. The `report` command accepts read-only roots in `RAS_STAGE2_FIXTURE_ROOTS` (semicolon-separated).

The plain `ga` variant (starter Green-Ampt layer) fails natively, as spec defect D-2 predicts, and has no runs. The historical run pairs match in datasets and non-volatile attributes (`evidence/stage2-fixtures/summary.json`). The archived Weise 7.0.1 oracle (`weise-701`) serves as the sediment bed material fixture: its layer is polygon-only. `crates/ras-preprocess-terrain/tests/stage2_parity.rs` checks nine fixtures, including the two local `both` versions and writes `evidence/stage2-parity/<variant>.json`.
