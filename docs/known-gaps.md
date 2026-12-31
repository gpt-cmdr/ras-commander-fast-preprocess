# Known gaps

ras-commander-fast-preprocess 0.3.0 is an **experimental** release. It ships only the
component classes whose products have been shown equal to native HEC-RAS output (see the
[equivalence record](equivalence.md) and [validation record](validation.md)). Every other class is **refused**: `stage1`, `stage4` and
`all` stop with exit code 3 and a `refused` record **before they write anything**, and the
geometry must be preprocessed by native HEC-RAS. Refusing is deliberate: the engine does not
approximate a component it has not qualified.

The qualified scope is `scope::QUALIFIED` in
[`crates/ras-preprocess-cli/src/scope.rs`](../crates/ras-preprocess-cli/src/scope.rs). Lifting
a refusal needs native equivalence evidence, an update to the applicable production
scope check, and an update of this page and the validation record.

`--allow-unqualified-component` (and `RAS_PREPROCESS_ALLOW_UNQUALIFIED_COMPONENTS`) exists for
validation only. With it the engine processes the 2D tables of such a geometry and still writes
no table for the unqualified component.

## HEC-RAS 6.6 Legacy Model Support

Use the exact September 2024 release label. `--allow-unqualified-component` cannot lift
6.6 component refusals. Legacy support excludes 1D rivers and pipe networks. Only the
tested storage and connection layouts have been verified. A pre-existing 6.6 geometry
must have the original 6.6 layout, without the three 7.x intermediate profile datasets.

Cold `build-hdf` accepts US Customary projects with an independent mesh and explicit
`--target-ras-version 6.6`. It needs the source terrain and material layers. The cold
route currently refuses the multiple-connection layouts in both Amite projects. The WA3 archive
also omits the external projection file named by RAS Mapper. Restoring the projected
CRS from the terrain did not resolve that connection limitation. A stock fast-mesh
0.2.0 run differed from native on 4 of 21 topology arrays in WA3 and 15 of 21 in the second Amite project.

For modified terrain, `all --out` checks the stored native face and cell products even
when `--compare` is absent. Missing or differing reference products cause exit 3 before
publication. This excludes cold MIDG02 and UPGU3 builds. Their new meshes also differed
on 5 and 6 of the 21 topology arrays, respectively. Use an existing geometry with the
correct terrain bindings for those replays. See the [measured results](validation.md#hec-ras-66-legacy-model-support).

Two native 6.6 runs of UPGU3 differed on one face despite matching stored mesh
coordinates and indexes. Only the original run matched the computed curve at that
face. The guard refused the other run. Use `all --compare` without `--out` to
inspect such differences before attempting publication.

A matching geometry alone does not establish plan, sidecar or solver support. Those
engines have independent version and feature checks.

## Refused component classes

| Class (component id) | Refused where | Reason |
|---|---|---|
| 1D bridges (`bridges`) | Outside the qualified standalone 7.0.2 flat-soffit layout | `all` admits only the single-reach unsteady layout with one rectangular opening, a flat broad-crested roadway, standard-step and pressure-weir flow (`Use High Standard Step = 0`), and Average Conveyance bridge friction (`validate_flat_bridge` + `qualified_bridges::qualify`). Other bridge modes remain refused for production; `bridge-htab` stays available as a diagnostic comparison mode (`mode: "diagnostic-comparison"`, `status: "unqualified"`). The Kentwood Average Friction Slope control matches all 51 free-flow rows and all 50 stored submerged curves bitwise in `bridge-htab` and still awaits write-back and solver qualification before production admission. Butte Creek matches the automatic maximum discharge and still differs in low flow and the pressure transition. Canal's widening pier caps match the retained face profiles and still differ in the rating curves. Baxter, WSPRO, stepped piers/abutments, and [sloped-soffit decks](#sloped-soffit-1d-bridges-and-roadway-overtopping-band) remain refused in production. [Bridge validation](validation.md#121-b1-bridge-family-of-curves) |
| 1D culverts (`culverts`) | Outside qualified US-customary, single-reach 7.0.2 unsteady layouts | The authored single box group and ordered box plus circular pipe groups qualify at the supported inlet chart and scale settings. Broad-crested weirs, uniform barrel roughness and no rating or connectivity overrides define the qualified options. The Fall River geometries include bridges; the two with retained run files match 49/51 curves, with two headwaters one binary32 step above native; their barrel layout is outside the qualified layouts and is refused independently of the bridges. Diamond matches the culvert arrays and has an independent bridge refusal. West Fork Calcasieu has unmatched families. [Unsteady corpus evidence](validation.md#unsteady-702-corpus-refusals). |
| Multiple openings (`multiple-openings`) | Every geometry | Not implemented: their tables depend on the bridge and culvert families above. |
| Inline structures (`inline-structures`) | Outside 1D-only HEC-RAS 7.0.2 geometry, or when a structure needs a separate rating family | The qualified weir, gated spillway, and unrated inline culvert-group forms produce an auxiliary HTAB, two reach cells and solver connectivity. Rating families, HTAB overrides, and mixed 1D/2D layouts require native preprocessing. [Validation](validation.md#inline-weirs-and-gated-spillways) |
| Other structure types (`other-structures`) | Every geometry | Not implemented or compared. |
| River reaches, cross sections, junctions (`river-reaches`, `cross-sections`, `junctions`) | Outside the qualified HEC-RAS 7.0.2 river layouts | `all` supports 1D-only geometry and a completed mixed geometry with one reach, one mesh, cross sections and weir-only laterals to the mesh. Mixed junctions and direct reach-to-mesh endpoints remain in diagnostic scope. |
| Lateral structures (`lateral-structures`) | Outside the qualified HEC-RAS 7.0.2 river layouts | The mixed writer requires bitwise agreement between the generated and stored default weir maps. |
| Storage areas, SA connections (`storage-areas`, `sa-connections`) | Outside a 1D-only HEC-RAS 7.0.2 geometry with cross sections, or a mixed Storage Area + 2D geometry without 1D river components | A storage-area-only geometry (no cross sections and no 2D flow areas) and mixed 1D/2D geometries with river reaches remain refused. Mixed SA + 2D geometries (qualified HEC-RAS 6.6, 7.0.1 and 7.0.2 layouts) compute the 2D tables and `Geometry/Storage Areas/Polygon Area`, keeping authored `Volume Elevation` curves, `Default Weir Connectivity` where present, and `GeomPreprocess` as stored. |
| SA connections with a rating family, culverts, or bridge mode | Layouts outside the qualified 7.0.2 box culvert, broad-crested SA/SA weir, and storage-to-2D weir forms | In 1D US-customary geometry, the engine generates rating families for qualified broad-crested weir-only SA/SA connections (single or multiple, including alongside unrated inline structures) and for a SA/SA connection with a level single box barrel, uniform roughness, and a level broad-crested crest. Mixed SA + 2D geometry supports the [single storage-to-2D weir form](validation.md#storage-connection-and-internal-2d-bridge-rating-families) with retained unrated solver connectivity. Other culvert or rating-family layouts and storage connections in bridge mode require native preprocessing. |
| Pump stations (`pump-stations`) | Outside qualified HEC-RAS 7.0.2 pipe or 1D-only geometry | The 1D scope covers one pump station with a cross-section outlet and a storage-area or same-reach cross-section inlet. Pipe endpoints and nonzero river-station offsets require separate qualification. [Validation](validation.md#1d-pump-stations-and-legacy-roughness) |
| Pipe networks, conduits, nodes (`pipe-networks`, `pipe-conduits`, `pipe-nodes`) | Any geometry not labelled `HEC-RAS 7.0.2 October 2026` | The stored pipe layout changes between HEC-RAS releases; only 7.0.2 is compared. `--allow-unqualified-component` does not lift this refusal. Re-save the project in HEC-RAS 7.0.2 first. |

## Refusals inside qualified classes

A geometry that holds one of these is refused as a whole, before anything is written.

| Item | Reason |
|---|---|
| Ungaged Area Lateral Inflow without a supported plan | The 1D compiler needs agreeing plans that name the gage cross sections. The qualified layout is a single US-customary reach with external ends, no structures, and enough room to insert the auxiliary sections. A detached native HDF with ungaged internal boundaries still needs its plan. |
| Simplified Physical Breach at other storage-area connections | The qualified L40 layout has an SA/SA connection whose downstream storage area also receives a lateral structure from the first cross section of a reach with an external head. Other storage-area breach layouts still need native preprocessing. |
| Unsteady Encroachments (`Unsteady Encroach Base Plan File=` / `Unsteady Encroach RS=`) | Refused at `1d-plan-geometry-refused` before anything is written (and at bridge qualification). An unencroached base plan carrying only disabled steady encroachment cards (`Encroach Param=-1` with no method-1 bridge node) is not falsely refused as encroached. |
| Cross sections with partial lids, or a lid soffit touching the ground | Closed lids are bitwise; these forms are not reproduced. |
| Multi-block (`> 2` blocks), full-span abutting, or overlapping obstruction layouts, or obstructions overlapping levees/ineffective blocks | Normal (mode 0) blocked obstructions with strictly separated inner limits (`left.right < right.left`) and multiple (mode 1) blocked obstructions up to two non-overlapping or abutting blocks whose union does not cover the full cross-section span (including boundary, higher-ground, and buried blocks, and levees outside the blocks) are bitwise. Normal-mode blocks that meet or overlap are refused as a HEC-RAS data error. Layouts with `3..=20` multiple blocks (native GUI editor cap: 20), full-span abutting unions, and other obstruction layouts remain fail-closed until qualified against native HEC-RAS 7.0.2 results. |
| Cross sections with invalid Manning's n stations or values on active intervals | The 1D table preprocessor refuses these inputs. Unused endpoint placeholders in legacy horizontal roughness tables are supported. See [1D pump stations and legacy roughness](validation.md#1d-pump-stations-and-legacy-roughness). |
| Inline structures without a supported crest profile or a unique pair of adjacent bounding sections | The engine cannot build the auxiliary HTAB or place the split cells. A two-point ground end face clipped by the crest at a shared endpoint, a crest touching the top of a vertical ground face, and identical interior vertical steps shared by ground and crest are supported. Interior vertical faces strictly straddling the other profile or mismatched vertical faces at one station still require native preprocessing. |
| A junction whose endpoint order is unknown (no plain-text `.g##` beside the HDF) | The endpoint order comes from the plain-text geometry. |
| Storage-area association tables | Production write-back requires a completed projected US survey foot (`PROJCS`) storage-area plus 2D (`SA+2D`) geometry with the qualified single-ring layout and existing output datasets. The qualified HEC-RAS 7.0.2 `SA+2D` layouts include Deficit & Constant, single-soils Green-Ampt (1 retained Windows HEC-RAS 7.0.2 fixture), two-dependency land-cover/soils SCS Curve Number (1 retained Windows HEC-RAS 7.0.2 fixture), and Percent Impervious. 1D storage-area association layouts (projected or `LOCAL_CS`) remain comparison-only via `--storage-association-replay`, and mismatched geometry/layer CRS families (`LOCAL_CS` vs `PROJCS`) are refused fail-closed. Other association layouts require native preprocessing. See [Validation](validation.md#storage-area-association-comparison-replay). |
| SI storage-area associations | Refused in normal operation and comparison replay. The HEC-RAS 6.6 and 7.0 example archives contain no SI 1D geometry with storage areas. See [the contribution criteria](roadmap.md#si-storage-area-associations). |
| Multipart or hole-bearing storage areas (more than one polygon part) | Refused in normal operation and comparison replay. HEC-RAS 7.0.2 geometry text stores one XY list per storage area. No multipart storage areas were found in the HEC examples or stock corpus. See [the contribution criteria](roadmap.md#multipart-or-hole-bearing-storage-areas). |
| Storage-area calibration overrides | Infiltration and Percent Impervious base and regional overrides are refused before writing in both normal operation and comparison replay. Qualification requires a native Windows HEC-RAS 7.0.2 witness for both override forms in each family. |
| 2D-structure family of curves | Kept as native HEC-RAS stored them. |
| Pumps with a 2D-area end but no stored centerline; pipe-node sampling on ground-line or ellipse terrain modifications | Not compared with native output. |
| Pre-7.0.2 drop-inlet and flap-gate pipe attribute layout | HEC-RAS 7.0.2 migrates it when it writes the geometry. |
| Results-driven `Encroachment Polygon` or cached encroachment outside the qualified singleton `SetIfHigher` form | Refused. Phase 3 admission is singleton-only and qualified on one model per form (`Example2DFloodway`). The [cached terrain replay](validation.md#phase-3-encroachment-and-legacy-levee) uses one stored TIN and unavailable results references. |
| `Levee1` outside the qualified singleton `SetIfHigher` form | The native-free path covers a US-customary, single-part centerline with a complete elevation profile and interior trapezoidal control sections with stored two-point lines. Other variants require an existing supported 7.0.2 companion or native preprocessing. See [Phase 3 validation](validation.md#phase-3-encroachment-and-legacy-levee). |
| Multi-part polygons with `Use ShapeFile Z Elevations` (native throws `IndexOutOfRangeException`) or terrain-sampled `Generate Boundary Elevations`; single-part shape-file-Z polygons missing finite Z coordinates when `Generate Boundary Elevations = 0`; named ground-line systems whose layer has control points; boundary elevations sampled from the terrain under HEC-RAS 6.6 | Not reproduced. Each refused layer is named in the message. |
| A non-circular ellipse whose face crossing has a zero binary32 discriminant | Native HEC-RAS throws and writes no tables; the engine reports an error. |
| Stage 2 layers that cannot be resolved (missing association file and no `External Dependencies` copy) | Native HEC-RAS writes no tables in that case. |

### Cross-section data checks and production limits

| Input | Production disposition |
|---|---|
| Horizontal Manning's n | The authored check limits the table to 20 usable positive rows. Unused zero terminal placeholders are excluded before the hydraulic row limit. The reader omits a legacy blank coefficient followed by \`-9999.0\` at strictly increasing stations after a valid positive row. Active invalid roughness, including an unpaired \`-9999.0\`, remains refused. |
| Friction height and vertical-variation roughness | These modes remain outside production scope. Authored checks cover usable friction-height rows and the first station, plus missing axes and coefficients in vertical tables. The unsteady-plan diagnostic applies to flow-axis vertical variation. |
| Levees and ineffective flow | Reversed authored active levees receive a data error. Equal active levee stations, zero-width or reversed Multiple ineffective intervals, and missing ineffective mode still require native preprocessing. |
| Blocked obstructions | More than 20 Multiple blocks exceeds the editor cap. Three through 20 Multiple blocks remain outside production coverage, as do full-span single blocks or unions, zero-width or reversed blocks, coexistence with ineffective flow, and missing obstruction mode. |
| Encroachment | Malformed active cards and unresolved river, reach, or station receive distinct diagnostics. Active unsteady plans and saved encroachment datasets continue to require native preprocessing, including fixed limits and other active methods. |
| Ice and partial lids | Ice inputs and partial lidded sections remain outside production scope. |

### Deferred terrain-modification qualification

The win702-a audit replayed the public Chippewa fixture and the retained Floodway
references. The controlled Muncie series has documented parity results. Its
optional external CLI fixture bundle was absent from this host.

| Form | Current behavior and retained evidence | 7.0.2 witness needed |
|---|---|---|
| Legacy `Levee1` | The Floodway singleton qualifies native-free construction with its stored elevation profile and trapezoidal control sections. The prepared-companion reader remains available for existing validated inputs. | Section profiles, nontrapezoidal sections, terrain-derived crest profiles, elevation control points, metric units, multipart and multifeature forms, and other legacy subtypes or merge modes. |
| Polygon face crossings | Public Chippewa and the controlled Muncie series cover constant elevations, control points, ShapeFile Z, and multipart rings and holes. | Isolated endpoint, vertex tangent, and face-on-ring coincidences, including hole boundaries and both face directions. |
| Ground-line face crossings | Public Chippewa covers channel, high ground, and bent levee. Floodway covers the legacy footprint at maximum section reach. Controlled Muncie cases cover the 7.0.2 behavior for named systems. | Isolated tangency and coincidence at ribbon edges, footprint endpoints, and overlapping neighboring ground lines. |
| Rectangles, triangles and trees | Public Chippewa covers rotated and unrotated affine shapes, trees with root wads, and overlap with other Phase 1/2 layers. | Isolated face-on-edge, corner and endpoint contacts, especially when tied with another layer. |
| Circles, ellipses and piers | Public Chippewa covers circles, axis-aligned and rotated ellipses, W-1 default and correction, and several pier cap layouts. The documented W workstream covers near-tangent and very shallow intersections. Circle tangency contributes no crossing in the implementation. An exact binary32 noncircular ellipse or pier-cap tangent returns an error because native writes no tables. | Exact noncircular tangent failure, isolated circle tangency, pier nose seams and boundary contacts, and W-1 at the unresolved angles and near-perimeter starts listed in [validation](validation.md#8-coverage-gaps). |
| Phase 3 stacks | A mixed stack or multiple features in either Phase 3 layer is refused. The 37 multi-layer geometries found in the 32-HDF audit use Phase 1/2 forms. The retained 7.0.2 Floodway controls reverse the priorities of cached encroachment and a constant polygon, changing ten property-table datasets while retaining identical face coordinates and connectivity. | Reuse the retained priority reversal. Capture overlapping stacks containing legacy levees, followed by tied and missing priorities and within-layer overlaps. |
| Polygon elevation flags | Multipart stored or constant elevations have coverage. Multipart terrain-sampled boundary elevations and multipart ShapeFile Z are refused. Single-part ShapeFile Z requires finite Z where Z supplies the perimeter profile. Overlength perimeter profiles and HEC-RAS 6.6 terrain-sampled boundary profiles are outside qualification. | Multipart terrain sampling with islands and holes, ShapeFile Z with both boundary flag settings, single-part missing/NaN Z and both XYZ and XYZM encodings with both boundary flag settings. The known multipart ShapeFile Z failure calls for a failure witness. An overlength perimeter profile requires its own failure or normalization witness. |
| Named ground-line systems with control points | The layer is refused if it has both named systems and control points. The two control-point layers in the feature audit have blank system names. | Single and joined named systems, snapping ties, junction control points, and a following unnamed feature on the same layer. |
| Clone terrain | The reader follows the clone's external links and applies the clone's own modifications. TXB2 has 7.0.1 parity with a native station-tie discrepancy between runs. Bosque `ElevRectangles` has link-resolution coverage. An unreadable target or an old `/Terrain` modification subgroup without a raster `File` remains an error. | Full paired Bosque and TXB2 7.0.2 replays, with repeated TXB2 captures to assess the station tie. A native witness for the legacy subgroup layout would establish its semantics. |
| Other layer layouts | Unknown types and modern ground-line subtypes, multipart ground-line features, finite reach with missing top width, invalid attributes or point ranges, and unsupported TIN topology fail at admission. | Valid authored examples for unknown supported layouts and native validation output for incomplete or malformed inputs. |
| Results-driven encroachment | The retained Floodway oracle covers a single cached `SetIfHigher` TIN with unavailable results references. Live or inaccessible result sources and other cached layouts are refused. | Results-present refresh before and after changing results and comparison with a stale cache. |

The Windows 7.0.2 example corpus ledger (re-verified on the `0.2.0` release candidate;
see [docs/equivalence.md](equivalence.md)) matches all 52 admitted stock geometries
bitwise and refuses 17 geometries fail-closed before writing anything. Each of the 17
refusals cites a 1D bridge guard, including the mixed Bald Eagle `g06`, `g08`, and `g10`
cases; six also cite a culvert guard. The post-`#68` unified 74-case 1D full-HDF audit
(`59` bitwise / `15` refused / `0` silent mismatches) covers stock 1D examples plus
public USGS ScienceBase Puerto Rico models. [Corpus replay and exclusion evidence](validation.md#133-windows-example-corpus-replay-on-current-main).

## Unproven items deferred to a later release (0.2.0 feature freeze)

The following items are under active investigation or in draft PRs and are **not**
admitted or claimed at parity in `0.2.0`:

- **1D Momentum bridges and Fall River 5-plan cluster (Position 4):** `Butte Cr. 0.22`
  momentum low-flow / pressure-weir transition, `beaver-momentum` curves `34, 35, 36, 40`,
  and `Fall River 10.1` culvert rows `531` and `757` (`830/832` rows bitwise; two rows one
  binary32 ULP above native). `3ReachUnsteady g01`, `3Reach_with_Lat g01`,
  `JunctionHydraulics g01`/`g02`, and `GroundwaterInterac g02` remain refused.
- **Additional refused 1D bridge classes (Position 5):**
  - `Diamond g01` (`pt 33` divergence at the upstream ineffective-flow break; refused).
  - `UnsteadyEncroachment g01` (`Use Momentum`, `Use Yarnell`, `Use EG for Pressure Criteria`; refused).
  - `Rio Grande de Manati` (`MN01`/`MN02`/`MN03`/`MN06`/`MN07`/`MN09`: compound soffits and pier caps; refused).
  - `Canal g01` (widening pier caps; refused).
  - `Kentwood` multiple openings (draft `#17`: zero-flow, grid, and tailwater tables bitwise, rating rows still open; refused).
- **2D Manning's n tie-break (`Kalamazoo g03`):** the classification-polygon batch-overlay fix closes the 8-face (`9609, 18485, 25705, 35434, 50978, 73449, 74114, 74126`) tie-break against the delivered HEC-RAS 6.6 `g03` reference (`0/118,633` face differences); confirmation against a native HEC-RAS 7.0.2 `g03` reference remains open for the verification campaign.
- **Stored-mesh 5.x/6.x to 7.0.2 structure and weir recomputation:** 2D flow-area property tables on the refreshed `BLE_A3 g01` 7.0.2 reference match `12/12` emitted datasets bitwise; native 7.0.2 stored-mesh structure/weir recomputation and cell minimum-elevation shifts from a 5.0.1 source mesh remain outside `0.2.0` scope.
- **Internal 2D bridge rating profiles and standalone 2D pump cell tables:** internal 2D bridge geometry profile reconstruction (drafts `#38`, `#41`, no hydraulic rating solver yet) and standalone pipe-free 2D pump inlet/outlet cell tables (`pipes --pump-cells-only`, draft `#60`) are deferred to a later release.

## Not validated

Processed, but with limited or no native comparison:

- HEC-RAS 6.4.x and earlier are refused regardless of flags. Other labels outside qualified
  6.6, 7.0.1 and 7.0.2 receive a warning by default and fail with `--require-supported-version`.
- Solver verification covers selected plans, including three [6.6 handoffs](validation.md#hec-ras-66-legacy-model-support).
- `write-back-1d` requires a completed 7.0.2 geometry with existing datasets and matching
  solver connectivity. Reconstructing a stripped geometry or writing a plan HDF from a 1D
  bundle uses `scripts/xs_tables/write_back.py`.

- Manning's n region `Internal Cells` matches native 7.0.2 in the Muncie g04 fixture and the strict Bald Eagle baseline. Native 7.0.1 differs in within-bin row order on Bald Eagle g01, g02, g03, g09 and g13, and Muncie g04. Bin order and membership agree in each case. See the [Windows baseline](validation.md#windows-baseline-at-93bf5bf).
- Muncie g02 and g04 pass the mixed-river `all` path and HEC-RAS 7.0.2 solver handoff. Stage-only commands and mixed 7.0.1 remain guarded. Bald Eagle g06 and g10 still require native preprocessing. Their non-bridge products can be checked with `all --compare --mixed-river-replay`. See the [mixed-topology comparison](validation.md#mixed-topology-diagnostics).
- Production `all` supports the completed HEC-RAS 7.0.2 Bald Eagle g08 C2 layout in US customary units. It requires a single river reach and mesh, one inline structure with auxiliary sections, one storage area reached by two weir-only laterals, and one sloped-deck energy bridge. At RS 103051 the user accepted a documented difference of 161/162 full-HDF datasets bitwise. Maximum differences are 0.004700 ft in free-flow headwater, 0.000488 ft in submerged headwater, and 33.281250 cfs in index-aligned submerged discharge. The HDF reopens after write-back. The difference remains reopenable for investigation. [Bald Eagle C2 validation](validation.md#bald-eagle-g08-c2-production-write-back).

- Manning's n region `Internal Cells` uses the 7.0.2 order. For 7.0.1 the [region comparison](validation.md#calibration-region-comparison-and-write-back) checks exact membership and bin order while allowing row permutations within each bin. Native HEC-RAS 7.0.2 unconditionally recomputes and overwrites `Internal Cells`, `Internal Faces`, and `External Faces` during geometry completion in the Muncie g04 and Upper Guadalupe 3 canaries, even when the mesh property tables are current. Region parity applies to the staged `.g##.hdf` tables. The solver uses the regenerated membership.
- Regional-watershed Vermilion has six differing long faces and five differing low-elevation centroids. The native-defect record describes the long-face integration race.

See [validation.md, section 8](validation.md#8-coverage-gaps) for the full list of coverage
gaps and [native-defects.md](native-defects.md) for the native HEC-RAS defects the engine
reproduces by default and the opt-in corrections.


## Carrier-free geometry HDF scope

The Windows 7.0.2 carrier-free cases cover pure 2D, one US survey foot
storage area with an authored elevation-volume curve and one gated outlet
to a single 2D area, single-reach 1D layouts in English units, and one
English-unit river reach connected to one 2D area by qualified lateral weirs.
The storage outlet layout also supports ungated internal weirs in that
2D area. Internal weirs with authored rating curves, culverts, bridge
openings, or gates remain outside the carrier-free scope.

The 1D writer requires authored GIS cut lines for every cross section, a
viewing rectangle, and reach and cut coordinates within the qualified Mapper
tolerance range. The structure-free route requires explicit hydraulic table
grids. The qualified lateral route supports one sharp-crested Hager weir
with default centerline alignment and an unmodeled outlet. It requires a
straight reach, bank stations at the cut endpoints, and an authored cut
vertex at each reach crossing. The banks, edges and interpolation surfaces
are generated from the authored reach and cuts. The qualified inline route
supports one undrawn broad-crested weir with zero skew, a single sluice
gate group, and adjacent three-vertex upstream and two-vertex downstream
cuts. It supports the legacy zero-count hydraulic table request, unsteady
contraction and expansion coefficients, and cross-section minor losses.
The pure 1D writer requires a raster-free project. The mixed river writer
requires explicit hydraulic table grids, a projected US survey foot Mapper
project, and weir-only laterals from the reach to its sole 2D area.
The writers refuse independent Mapper bank, edge, or interpolation inputs,
SI river layouts, multiple reaches, junctions, bridges, culverts, multiple
opening structures, and unsupported lateral controls. Additional connections
are outside the mixed river layout.

The 2D writer requires both a Mapper project and a mesh handoff. It refuses
SI and multipart storage areas, storage-area calibration overrides, pipe
networks, mesh refinement regions, multipart mesh perimeters and
unqualified connection layouts. `build-hdf` applies its scope checks
even when an existing-HDF command supports the component. Scope refusals
exit with code 3 and create no file.

Within this 2D cold-build scope:

- **2D boundary condition lines:** Each authored 2D boundary condition line is
  classified against the 2D flow area perimeter as `External` or `Internal` and
  writes `Geometry/Boundary Condition Lines/{Attributes, External Faces,
  Internal Cells, Internal Faces}` (omitting empty face/cell tables). Internal
  face walks match native HEC-RAS 7.0.2 `FacesAlongPolyline` (a greedy
  start-to-end advancing face walk) while refusing fail-closed if any walked
  internal face lands on a perimeter face or collides with an external boundary
  condition face. Lines that cross or touch the perimeter while entering the
  interior (including reflex-vertex contacts), degenerate or zero-length lines,
  incomplete internal cell/face bindings, and distinct external lines whose
  covered intervals overlap over positive length on the same face are refused
  fail-closed.
- **Infiltration layer discovery:** When both `--infiltration` and
  `--no-infiltration` are omitted, `build-hdf` auto-discovers a single
  infiltration layer declared in `.rasmap` by reading only the root `LC Type`
  attribute (`Infiltration*`) and ignoring plain `Soils` virtual-dependency
  layers; when auto-discovered, `build-hdf` emits a stderr notice and records
  `infiltration_auto_discovered` in the JSON receipt. Pass `--no-infiltration`
  (mutually exclusive with `--infiltration`) to opt out explicitly. Multiple
  infiltration layers without `--infiltration`, corrupt selected infiltration
  layers, and missing or unreadable declared classification layer files that
  cannot be ruled out as plain `Soils` or an already-bound layer are refused
  fail-closed.
- **Standalone `fast-mesh` envelope agreement and staleness checks:** Older
  `fast-mesh 0.2.0` standalone mesh envelopes may carry `Locked = 1` in
  `Geometry/2D Flow Areas/Attributes`. When every other byte of every area
  attribute row matches identically, `build-hdf` accepts an envelope/authored
  `Locked` pair of `(1, 0)` and writes the authored `Locked = 0` to the output
  geometry. An authored locked area paired with an unlocked envelope `(0, 1)`,
  contradictory duplicate `2D Locked=` entries in `.g##`, invalid `Locked`
  values (`> 1`), and any non-`Locked` attribute mismatch remain refused
  fail-closed. When authored `.g##` includes `Storage Area 2D Points`,
  `build-hdf` also validates point count and coordinates against mesh
  `Cell Points` (within fixed-width text rounding tolerance) and refuses stale
  meshes on mismatch; breakline-only edits in `.g##` that leave perimeter and
  stored cell seed points unchanged are not covered by the cell-point staleness
  check.
- **Cross-directory `.rasmap` raster bindings:** When `--out-hdf` sits in a
  different directory than `.rasmap`, relative raster references from `.rasmap`
  are rebased cleanly against `--out-hdf`'s parent directory so the written HDF
  resolves its layers relative to itself (refusing fail-closed if the two
  directories sit on different filesystem roots). When `.rasmap` and `--out-hdf`
  share a directory, relative references are stored verbatim.

For carrier-free `build-hdf` raster file-date attributes, `Infiltration`,
`Percent Impervious`, and `Soil` are native-attested at `<Area>` and
`<Area>/<Layer>` only (`BaldEagleDamBrk.g09.hdf`). Their `/Geometry`-level
`File Date` and `Date Last Modified` attributes are inferred by analogy and not
attested; no L1 credit rests on the `/Geometry`-level values of those three
families until a receipt-proven 7.0.2 build with those layers bound exists.

For the qualified two-area configuration, one gated weir joins two areas
sharing the land-cover association with scalar Manning's n and no calibration
regions. With saved base values present, the first area hashes them. The
second hashes the same class names and an all-NaN base array. This completion
metadata behavior is present in both retained 7.0.2 exports of the example.
Other multi-area arrangements with distinct possible base hash inputs are
outside the qualified scope.


### 2D culvert endpoint connectivity

The dedicated 7.0.2 barrel-cell command refuses storage-area endpoints,
multi-barrel groups, non-explicit centerlines, boundaries or vertices, and
endpoints outside or inside overlapping real cells. It also refuses gate
groups, rating curves and overridden connection connectivity. This scope
covers the endpoint-cell products. The full-geometry preprocessing guards
and hydraulic rating-family scope remain in force.

### Sloped-soffit 1D bridges and roadway-overtopping band

Production admission (`validate_flat_bridge` + `qualified_bridges::qualify`)
admits only standalone 7.0.2 single-opening flat-soffit bridges using
low-flow standard step, pressure-weir high flow (`Use High Standard Step = 0`),
and Average Conveyance friction. Sloped-soffit decks, `Use High Standard Step != 0`,
and stepped piers or abutments are refused on the production path (`all`);
`bridge-htab` stays available in diagnostic comparison mode
(`mode: "diagnostic-comparison"`, `status: "unqualified"`).

On the retained 7.0.2 `be-bar-103051-deck-only` control (Bald Eagle Cr., Lock
Haven RS 103051 with piers and abutments removed via `GeomBridge`, keeping the
sloped soffit `650.21 -> 648.1 ft` and `Use High Standard Step = 1`):

- **Generated free flow:** `51/51` discharges bitwise (`Qmax = 700,000`,
  `Qt = 320,940.28125`, `Qlow = 294,513.40625` cfs) and `46/51` headwaters
  bitwise. Five rows (`40–42` and `46–47`) remain one binary32 ULP
  (`-0.000061 ft`) below native; point `47` dips in the raw solve and is
  flattened to point `46`'s plateau by storage cleanup.
- **Cold free-flow replay:** `42/49` bitwise. Cold points `1` (`+0.003113 ft`)
  and `2` (`+0.000061 ft`) lack the range search's stage history; the warm
  generated sweep reproduces both bitwise.
- **Stored submerged curves:** `34/50` bitwise (`21/21` below-soffit curves
  `1–21` bitwise; `32/51` packed `Info` rows bitwise; `862` vs `884` packed
  `Values` rows). The remaining 16 curves are concentrated in the
  sloped-soffit + roadway-overtopping tailwater band (`661.2–674.5 ft`):

| Curve | Tailwater (ft) | Native / Rust rows | Max error (ft / ULP) | Diagnosis |
|---:|---:|---:|---:|---|
| 32 | 664.536499 | 19 / 18 | 0.071106 / 1,165 | Curve 31 lower headwater prevents the separation knot. |
| 33 | 666.201172 | 20 / 19 | 1.315308 / 21,550 | Raw headwater dip triggers an earlier meeting. |
| 34 | 667.865784 | 24 / 20 | 1.316956 / 21,577 | Earlier meeting in the sloped-soffit + roadway band. |
| 35 | 669.530457 | 23 / 20 | 1.317566 / 21,587 | Earlier meeting in the sloped-soffit + roadway band. |
| 36 | 671.195068 | 23 / 17 | 1.558105 / 25,528 | Earlier meeting in the sloped-soffit + roadway band. |
| 37 | 672.859741 | 23 / 17 | 0.593201 / 9,719 | Earlier meeting in the sloped-soffit + roadway band. |
| 38 | 674.524353 | 21 / 20 | 0.268433 / 4,398 | Missing separation knot after curve 37 ends early. |
| 22 | 647.890137 | 18 / 18 | 0.000061 / 1 | One-ULP headwater residual on the same discharge grid. |
| 27 | 656.213318 | 15 / 15 | 0.000061 / 1 | One-ULP headwater residual on the same discharge grid. |
| 28 | 657.877991 | 14 / 14 | 0.000000 / 0 | Terminal discharge differs by about 0.22 cfs. |
| 29 | 659.542603 | 15 / 15 | 0.000061 / 1 | Interior one-ULP headwater and terminal discharge differ. |
| 30 | 661.207275 | 16 / 16 | 0.002563 / 42 | Interior headwater and terminal discharge differ in the sloped-soffit + roadway band. |
| 31 | 662.871887 | 17 / 17 | 0.075867 / 1,243 | Lower headwater at 479,631.6 cfs on the same grid. |
| 40 | 677.853638 | 18 / 18 | 0.000061 / 1 | One-ULP headwater residual on the same discharge grid. |
| 41 | 679.518250 | 18 / 18 | 0.000061 / 1 | One-ULP headwater residual on the same discharge grid. |
| 44 | 684.512207 | 19 / 19 | 0.000061 / 1 | One-ULP headwater residual on the same discharge grid. |

## Pre-existing stored-fixture test baseline items

Two stored-fixture integration tests fail on the unpatched `dev` baseline (`0e289ba4`) when `RAS_PREPROCESS_REQUIRE_FIXTURES=1` is set and are tracked explicitly so they cannot mask new regressions:

1. **`legacy_levee_without_companion_bitwise` (`crates/ras-preprocess-cli/tests/terrain_mods.rs`):** Requires optional environment variable `RAS_PREPROCESS_LEVEE1_FIXTURE` (`Example2DFloodway.g01.hdf` without a companion `.levee1.json`), which is not staged in the shared stored-fixture tree. Panics with `FIXTURE_MISSING` under `RAS_PREPROCESS_REQUIRE_FIXTURES=1`.
2. **`qmax_whole_families` (`crates/ras-preprocess-xs/tests/native_culvert.rs`):** Asserts pre-replacement row counts (`qmax-beaver`: `777` vs replaced 7.0.2 native `773`) and awaits the dedicated culvert `qmax` fixture-replacement and authored `max_flow` guard follow-up PR.

