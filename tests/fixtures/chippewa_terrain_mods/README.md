# Public CI Fixture: Chippewa_2D Terrain Modifications

This compact, self-contained fixture is derived from the public HEC-RAS 7.0 example project
`2D Sediment Transport/Chippewa_2D` (433 cells, 354 real cells, 814 faces, 461 face points,
pure 2D flow area `Perimeter 1`, Composite LC + Multiple Face Manning's n + Sediment Bed Material).

## Terrain Modification Layers (`External Dependencies/100ft.hdf`)

Six modification layers were authored into `External Dependencies/100ft.hdf` and registered in
`Chippewa_2D.rasmap` by [`scripts/build_chippewa_terrain_mods_fixture.py`](../../../scripts/build_chippewa_terrain_mods_fixture.py)
so that every currently qualified modification type and merge mode crosses 2D mesh faces (135
obstructed faces, 97 faces with changed minimum elevation, 57 cells with changed minimum elevation):

| Priority | Layer | Type / Subtype | Authoring path | Merge mode(s) & features |
|---:|---|---|---|---|
| 0 | `Channel_FaceCross` | `Levee` / `Channel` | `RasTerrainModWriter.add_channel_modification` | `SetIfLower`, bent 3-vertex channel ribbon TIN crossing faces |
| 1 | `Fill_GroundLine` | `Levee` / `Levee` | `RasTerrainModWriter.add_fill_surface_modification` | `SetValue`, straight fill surface crossing faces |
| 2 | `Levee_FaceCross` | `Levee` / `Levee` | `RasTerrainModWriter.add_high_ground_modification` | `SetIfHigher`, bent 3-vertex sloped levee with asymmetric side slopes (2.0H:1V / 2.5H:1V) crossing faces |
| 3 | `Pond_ControlPts` | `Polygon` / `Multipoint` | `RasTerrainModWriter.add_modification_polygon` | `SetValue`, `Generate Boundary Elevations = 1` (`boundary_from_terrain`) + 3 interior `Control Points` crossing faces |
| 4 | `Polygons_Const` | `Polygon` | RAS Mapper `/Modifications` HDF layout (chunked + gzip) | Constant polygons crossing faces: `SetValue`, concave `SetIfLower`, overlapping `Add` |
| 5 | `Ellipses_FaceCross` | `Circle` | RAS Mapper `/Modifications` HDF layout (chunked + gzip) | Circle (`SetIfHigher`), axis-aligned ellipse (`SetIfLower`), rotated non-circular ellipse (`angle = 32.5 deg`, `SetValue`, exercises native defect W-1 on 7 faces), overlapping circle (`Add`) |

## Native Oracle Verification

`Chippewa_2D.g01.hdf` was preprocessed on local disk through RAS Commander (`RasCmdr.compute_plan`
with single-worker managed thread pool, `clear_geompre=True`, `force_geompre=True`) under both
HEC-RAS 7.0.1 (`HEC-RAS 7.0.1 June 2026`) and HEC-RAS 7.0.2 (`HEC-RAS 7.0.2 October 2026`).

- **7.0.1 vs 7.0.2:** all 28 2D flow-area datasets are bitwise identical.
- **Engine vs native (7.0.1 and 7.0.2):** bitwise identical across Stages 1–4 (`814/814` faces,
  `461/461` face points, `433/433` cells, `12,682/12,682` cell volume-elevation values).
- **W-1 opt-in correction (`--correct-rotated-ellipse-crossings`):** modifies exactly 7 faces on
  `Ellipses_FaceCross` and records correction `hecras-rotated-ellipse-face-crossings`.

The committed `Chippewa_2D.g01.hdf` is the native HEC-RAS 7.0.2 oracle.

## Provenance

Public HEC-RAS example data only (no private or proprietary models).
