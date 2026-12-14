# Planet control over the local socket

Use [MCP control](architecture.md#mcp-control) for discovery, initialization and shutdown.
The same native tools are available through either bridge, in a window and with
`--mcp --headless`. A tool returns an object in `structuredContent` and the same JSON in
`content[0].text`. Tool errors have `isError: true`, an explanation and no readings.
Read `tools/list` on the selected instance. Unsupported keys are errors.

Use unsigned decimal strings without leading zeros for 64-bit seeds, identities and time controls.
Integer JSON numbers from 0 through 9007199254740991 are also accepted for these arguments.
Local voxel coordinates use signed integers as described below. All 64-bit identifiers are decimal strings.
Times are exact reduced rational strings such as `"0"`, `"2855000000"` or `"1/128"`.
Ages are in Julian years. Vectors are arrays in planet X, Y, Z order.

## Native calls

| Tool | Arguments | Result |
| --- | --- | --- |
| `game_get_state` | none | Current state and last presented frame, if any. |
| `game_screenshot` | none | Local PNG and metadata of that submitted frame. |
| `game_start_planet` | `seed`, `surfaceRefinements` (0, 1 or 2), `stepCount`, `targetStep`, optional `mixingAmplitude` (number from 0 to 1) | Start a new four-shell run with 200, 800 or 3200 initial volumes. |
| `game_save_planet` | optional `slot` | Save the committed boundary observed at acceptance. |
| `game_load_planet` | optional `slot` | Open an archived boundary in a new paused run. Available before starting a planet and while a run is active. |
| `game_advance` | `runIdentity`, `revision`, `steps` | Request a positive number of main steps, capped at the end of Deep Time. |
| `game_run_to` | `targetStep` | Request an absolute main step in the current run. |
| `game_pause` | none | Stop at a committed boundary. |
| `game_resume` | none | Continue toward the retained target. |
| `game_enter_day_time` | none | Enter Day Time explicitly at the final main step. |
| `game_advance_day_time` | `runIdentity`, `revision`, `numerator`, `denominator` | Request one positive rational interval in seconds. |
| `game_set_view` | one or more view properties below | Edit the shared player view. |
| `game_set_local_view` | one local view action below | Enter, leave or edit the native terrain view. |
| `game_query_local` | optional `screen` or `voxelCoordinates` | Inspect native terrain without editing the view. |
| `game_query` | `positionMeters: [x,y,z]`, `screen: [x,y]` or neither for the current selection, optional `halfWidthMeters` and `radiusMeters` | Read a point and optionally inspect its surrounding cube or sphere from one committed sample. |

Successful commands return a state observation. Poll `game_get_state` until the requested
boundary is confirmed. Supply the observed `runIdentity` and `revision` on relative advances
so that retries and pipelined requests cannot advance twice from the same observation.
Never infer completion from an accepted command, an image, or the passage of wall time.

The dimensionless `mixingAmplitude` defaults to 0.01. Set it to 0 for an unmixed
planet at the selected resolution. Both `0` and `-0` start a run with amplitude `0`.
The amplitude specifies the initial composition together with the seed and stays
fixed for the run, including after saving and loading. The desktop new-planet form
uses the same input.

## Saving and loading

Omit `slot` to use the same default slot as the desktop Save and Load controls.
Use 1–32 lowercase ASCII letters, digits, hyphens or underscores in a named MCP slot.

An accepted command returns a regular state observation with `storage`, and subsequent
`game_get_state` observations retain the latest accepted operation. Read `storage.operationNumber`
from the reply and compare it when polling. Operation numbers are decimal strings scoped to the
game instance. A single storage operation can be pending at a time.

- `kind` is `save` or `load`. `phase` is `pending`, `succeeded` or `failed`.
- `boundary` describes the snapshot retained by an accepted save or the source snapshot
  of a successful load. It has `runIdentity`, `revision`, `step`, `stepCount`, `timeMode`,
  `elapsedSeconds` and `ageYears` in the same formats as the live sample. For a save,
  wait for `phase: "succeeded"` to confirm that the boundary reached the slot.
  Success includes the archive size in `byteCount` as a decimal string.
- A failed operation has an `error` string. Immediate refusals, such as a save without
  a committed planet or another request while storage is busy, are normal tool errors.
  A rejected request leaves the latest accepted operation available.
- After a successful load, the live sample has a new `runIdentity` and is paused at the
  archived boundary. Its `origin` object records the archived boundary in the same format
  as `storage.boundary`. It stays with the imported run as that run advances. Pass the live
  identity and revision to an advance command.

## Observations

Before any run or storage request, state has exactly `worldAvailable: false`, `headless` and `inspectorVisible`.
The original screenshot keys are `path`, `width`, `height` and `inspectorVisible`.
An active request adds `runIdentity`, `seed`, `surfaceRefinements`, `mixingAmplitude`,
`stepCount`, `targetStep` and `phase` (`initializing`, `running`, `pauseRequested`, `paused` or `failed`). Failures
include `error`. While no committed world exists, measurements and physical time are absent.

A committed state, query and rendered planet share the following top-level keys.
Compare them on the same instance before comparing readings.

- `runIdentity`, `revision`, `step`, `stepCount`, `timeMode` (`deepTime` or `dayTime`),
  `elapsedSeconds` and `ageYears` identify the committed sample.
- `worldAvailable` is true. `initialPointCount` is the starting resolution established
  by `surfaceRefinements`. `pointCount` counts the material volumes in this revision.
  The inspector calls them **Initial volumes** and **Active volumes**. Record `seed`
  and `mixingAmplitude` with `initializationVersion`, the numeric mixing algorithm
  version retained by this run. It is absent until a committed snapshot exists.
  `view` describes the camera and selection. `targetStep` is the requested boundary.
  The state also totals `massKilograms` and `internalEnergyJoules` over the entire inventory.
- A state may contain `presented` for the last submitted frame of this run.
  A screenshot describes only its own frame. It includes the planet `viewport` as
  `{x,y,width,height}` in image pixels, `aspectRatio`, the section `scale` when applicable
  and a normalized `marker` for a visible selection. Open its PNG before inspecting state.
- Queries put measurements in `reading`. A selected site on a rendered frame also
  has a `reading`. Each reading includes `positionMeters`, `occupied`, `signedHeightMeters`,
  `referenceRadiusMeters`, `centerOfMassMeters`, `depthMeters`, `crossings` and
  `gravityMetersPerSecondSquared`. Signed height zero is the equal-volume sphere centered
  on the center of mass. Depth zero is the exposed material boundary. Null denotes an
  unavailable measurement, including temperature and pressure if an occupied
  volume lacks thermal data. Vacuum omits material fields and can have a
  gravitational field and a negative height.
- Occupied readings provide `point`, `volumeCubicMeters`, `massKilograms`,
  `internalEnergyJoules`, `temperatureKelvin`, `pressurePascals`, `densityKilogramsPerCubicMeter`,
  `ironMassPercent`, `liquidMassPercent` and `components` for the containing volume.
  `cornersMeters` gives the four corners. A component's `massFraction` divides its
  mass by the volume's total mass. Solid and liquid amounts are in kg. The gravity
  layer uses `meanGravityMetersPerSecondSquared`, the norm of the volume mean acceleration.
  The local probe reports the vector `accelerationMetersPerSecondSquared` and its norm.
  A surface pick includes all ray crossings in distance order with the occupied-side
  point index. A fixed XYZ query uses position ownership, including on rounded boundaries.

## Point and neighborhood readings

Select a point on the globe, cut or local terrain with the inspector open. The
inspector shows the point and cubes with edges of 200 km and 1,000 km. The projected
point and both cubes use the frame's retained snapshot. Moving the camera or changing
the layer keeps the physical data at that fixed site. A restored run starts with a
fresh view and selection.

Add a finite positive `halfWidthMeters` to `game_query` to read a cube centered on
`reading.positionMeters`. Use 100000 and 500000 in separate calls to compare with the
inspector. Queries leave the selection and simulation state alone. The returned
`neighborhoods` array has one entry for such a request. A rendered frame with
neighborhood readings puts both entries in `neighborhoods`, smaller first. The same
`runIdentity` and `revision` apply to the point and every cube in one response. Match
both values when comparing across responses. A failed neighborhood measurement appears
as `neighborhoodError` alongside the point on a rendered frame, or as a tool error
for `game_query`.

A neighborhood entry contains the following measurements in SI.

| Field | Physical support |
| --- | --- |
| `halfWidthMeters`, `lowerMeters`, `upperMeters` | Requested half width and represented bounds along the planet axes. |
| `queryCubicMeters`, `occupiedCubicMeters` | Volume of the cube and its intersections with material volumes. Their ratio gives the occupied share. |
| `massKilograms`, `internalEnergyJoules` | Integrals of the conserved fields over those intersections. |
| `occupiedMeanDensityKilogramsPerCubicMeter` | Mass divided by occupied volume. |
| `massWeightedTemperatureKelvin` | Local equilibrium temperatures weighted by the mass inside the cube. |
| `volumeWeightedPressurePascals` | Local equilibrium pressures weighted by the occupied volume inside the cube. |
| `liquidMassKilograms`, `liquidMassPercent` | Integrated liquid mass and its percentage of total mass. |
| `components` | Intersected mass and mass fraction for each component, with solid and liquid masses when available. |
| `contributions` | `point` indices in this revision, with `occupiedCubicMeters` and `fractionOfPoint` for each intersected volume. `fractionOfPoint` divides by that point's full geometric volume. |

A cube wholly in vacuum has zero occupied volume, mass, internal energy and liquid
mass. Its component and contribution lists are empty. Material density, temperature,
pressure and liquid mass percentage are null. A point in vacuum can have a partly
occupied cube. The region phase totals integrate local
phase masses across interfaces. The point gravity reports the field at the selected
XYZ, and the gravity layer uses the magnitude of the containing material volume's
mean acceleration. Neighborhood entries contain material and thermodynamic quantities.

## Spherical selection

Add a finite positive `radiusMeters` to `game_query` to find matter volumes that intersect the
closed sphere centered on `reading.positionMeters`. The center can lie anywhere, including in
vacuum. The optional `sphere` object echoes `radiusMeters` and gives `candidates`, the point
indices selected by the spatial search, and `hits`, the confirmed intersections. Each hit has a
`point` and `positiveVolume`. A tangent hit has `positiveVolume: false`. Both lists are sorted by
point index and contain each index once. Interpret their indices on the reply's `runIdentity`
and `revision`. This query reports geometric intersections. Contact area and volume integrals
use their respective physical supports.

Use both optional arguments to read the cube and sphere around the same point on the same
committed sample. In local terrain view, provide explicit `positionMeters` to `game_query`.
`game_query_local` reads the voxel or view ray separately.

### Paused S09h control

The headless MCP check runs the same seed 42 planet from 800 initial volumes to step 5 of
16. Revision 6 retains 802 volumes at `45048474000000000 s`. It reads each fixed XYZ
through the native query, opens the production cut through the interface and checks the same
positions while local terrain is active. The local view's ray crosses the exterior of that
planet. For the unlit site, the Jolt hit lies 0.011529609852309441 m farther along the ray
than the physical surface crossing. The displayed voxel edge is 0.125 m. The cut and local
frames show their ordinary projections at their respective scales.

| Fixed XYZ in metres | Candidate indices found | Positive-volume sphere hits at both 0.0625 m and 0.5 m |
| --- | ---: | --- |
| `(-2496000, 1872000, 2340000)` | 7 | 403 |
| `(-2269132.8125, 1872000, 2340000)` | 9 | 402, 403 |
| `(4955416.582553762, 3613067.219864894, 1964482.9095323358)` | 3 | 760 |
| `(7504000, 1872000, 2340000)` | 0 | None |

On macOS arm64, baseline `db5f23cf` and candidate `f04530e1` agreed on the point readings,
cut and local terrain metadata. The saved globe, cut and local PNG hashes also agreed.
At the interface, the median point round trip was 12.51 ms on the baseline and
12.62–13.12 ms across two candidate runs. The candidate with the 0.0625 m sphere took
12.68–13.69 ms. Each per-run median covers seven batches of sixteen sequential socket
calls and includes point inspection, JSON encoding and socket transport. These timings
cover one site, one paused planet and the local MCP path. The whole headless process
peaked at 110.0 MiB RSS on the baseline and 110.1–110.6 MiB on the candidate runs.

The comparison was repeated on `6fa80db2` with identical point and view readings and
PNG hashes. The median round trips were 12.69 ms for the point and 12.73 ms for the
point with the 0.0625 m sphere. `a3f280dc` differs from that build by documentation only.

Use separate checkouts at `db5f23cf` to build the baseline game and `0f2cd844` to run the
historical route. Run each script from its own checkout so it loads that revision's Python
helpers and MCP bridge. The historical route writes `.out/509-baseline/receipt.json` with
`withSphere: false`. Use a fresh output directory for each run.

```sh
# In the db5f23cf checkout
mise run build

# In the separate 0f2cd844 checkout
mkdir -p .out
python3 @app/test/planet/verify_spatial_interaction.py \
    /absolute/path/to/db5f23cf/.out/app/derivean .out/509-baseline

# In the candidate checkout
mise run build
python3 @app/test/planet/verify_spatial_interaction.py \
    .out/app/derivean .out/509-planet-check \
    --baseline /absolute/path/to/0f2cd844/.out/509-baseline/receipt.json
```

## View properties

Use `longitudeRadians`, `latitudeRadians`, `zoom`, `inspectorVisible`, `daylight` (initially true),
`section` (boolean), `sectionAngleRadians`, `sectionZoom` and `layer` (`iron`, `temperature`, `pressure`,
`density`, `liquid` or `gravity`). Pick with `screen: [x,y]` normalized from the top left
of the planet viewport, or select `positionMeters: [x,y,z]` in the fixed planet frame.
Use `depthMeters` to move inward from a selected surface. The two coordinate systems are
mutually exclusive. In one edit, pick with the updated globe camera in the existing
viewport and current projection mode, then apply depth, section and inspector changes.
Selecting a fixed XYZ site outside the current plane reorients the cut through that
site. Picking within the cut keeps its plane. Both zoom controls range from 0.25 to 32.
Returning to the globe with `section: false` keeps the globe camera.

For an open cut, `view.sectionRight` and `view.sectionUp` give its two unit axes in
planet coordinates, pointing right and up on the image. The read-only
`view.sectionOffsetMeters: [horizontal, vertical]` locates the image center relative
to the center of mass along these axes. A positive vertical offset points up.
Compare both axes and this offset when matching views across screenshots, states
and queries. The angle alone cannot identify the plane. Reapplying the current
angle keeps both axes, including after an off-center pick. Unit zoom restores
the centered view with offset `[0,0]`.

## Local terrain view

Use `game_set_view` to select a site on the globe or cut. Call
`game_set_local_view` with exactly one action.

| Argument | Action |
| --- | --- |
| `enabled` | `true` enters at the retained site. `false` restores the previous globe or cut. |
| `positionMeters` | Enter at a fixed planet XYZ position in meters. |
| `orbitRadians` | Rotate by `[horizontal, vertical]` radians around the local focus. |
| `zoomFactor` | Magnify the orthographic view by a positive factor. Values above one show a smaller span. |
| `panMeters` | Move the local focus by `[right, up]` meters in the camera plane. |
| `daylight` | Enable or disable direct sunlight for the local view. |
| `screen` | Select the native voxel at normalized viewport coordinates. |

Use `game_query_local` with `screen: [x,y]` measured from the top left of the planet
viewport. Omit the arguments to use the center `[0.5, 0.5]`. The screen ray reports
the native voxel selection and the Jolt collision separately. Use `voxelCoordinates: [x,y,z]`
instead to inspect an index in the loaded native grid. A ray and a fixed index are
mutually exclusive. Coordinates are signed decimal strings without leading zeros.
Safe integer JSON numbers from −9007199254740991 through 9007199254740991 also work.
Output indices are signed decimal strings. The index identifies the same 0.125 m
planet-aligned cube across camera movements and local render origin changes.

While the local mode is open, use `game_query` with `positionMeters` for a physical
point reading, or `game_query_local` for a viewport ray. Leave the local mode to
edit the retained globe or cut with `game_set_view`.

`game_get_state.localTerrain` describes the active request. A `pending` request awaits
terrain or appearance. `ready` covers the requested revision. `stale` describes a
complete publication at an earlier `revision` while `requestedRevision` advances.
`failed` includes an error. `selectionIdentity` identifies the local visit.

In a window, `game_query_local` waits for submission of the active local publication
in the current run. Until then it reports `localTerrain.phase` as `pending` and
query results as `unavailable`, with the requested revision and selection identity.
The window can be ready in `game_get_state.localTerrain` while its query is pending.
A failed request keeps its error.

A matching submitted frame supplies its own revision, camera, viewport and
`frameNumber`, including when the submitted publication is `stale`. Match the
decimal string `frameNumber` when comparing a screenshot and a local query on
the same instance. Each submission can advance this number with the same physical
revision. A headless CPU query uses the retained local publication without a
submitted frame number. `game_query` with `positionMeters` reads the committed
physical sample independently of local terrain submission.

- `localTerrain` reports `focusMeters`, `spanMeters`, `voxelEdgeMeters` and `daylight`,
  along with `towardLight`, `irradianceWattsPerSquareMeter` and
  `halfResponseWattsPerSquareMeterSteradian` from the displayed frame.
  With [daylight](planetary-light.md) and a valid stellar sample, the frame includes
  `starDistanceMeters` and `directLightOccluded` for direct reflection at the
  representative surface, independent of how much of the disc the eye sees.
  `irradianceWattsPerSquareMeter` is the unattenuated normal flux even when
  occluded, or zero with daylight disabled, when both extra fields are absent.
  `camera` describes the orthographic origin, relative center, basis, width, height,
  depth, pixel dimensions and `metersPerPixel` of the available projection.
- `localTerrain.regions` contains the stream's `selection` identity, `regionCount`,
  `readyRegionCount`, `reusedRegionCount` and `surfaceFaceCount`, with `geometryMilliseconds`,
  `collisionMilliseconds`, `firstReadyMilliseconds` and `completeMilliseconds` where available.
  `localTerrain.appearanceMilliseconds` measures the worker's appearance preparation.
  A local screenshot adds `localTerrain.frameMilliseconds`, the CPU wall time from
  drawing entry through GPU command submission. GPU execution, PNG encoding and IPC
  are outside this interval.
- A screen query gives the ray with `originMeters`, `direction` and `maximumDistanceMeters`.
  `selection`, `collision`, `support` and `matter` report `status` independently.
  Statuses include `unavailable`, `miss` and `hit`. A collision or support hit carries
  `voxelCoordinates`, `face`, `positionMeters`, `distanceMeters` and `hasVerifiedSupport`.
  The physical ray hit gives `reading` with the S01 position, material, height and depth.
  A click stores `localTerrain.selection` and its inspection `localTerrain.reading`
  for the selected voxel. A click into known empty space clears the selection.
  `game_query_local` keeps those fields for the retained selection. Read the
  inspector's submitted neighborhoods through `game_get_state.presented`.
  Use `game_query` with `positionMeters` and `halfWidthMeters` to measure a cube
  around the physical ray hit or any other position.
- A selected or requested voxel has `voxel.status` of `unavailable`, `empty` or `occupied`.
  It gives `coordinates` and, within a loaded region, `regionCoordinates`.
  Occupied voxels have `exposedFaces`, `volumeContributions` and `exposedContributions`.
  `texture`, when present, gives the one texture `identifier`, the source material
  and the S04 channel values used by the renderer.

Compare the fixed XYZ reading, local projection and collision using the same
confirmed run identity and revision. View actions leave the physical sample unchanged.
