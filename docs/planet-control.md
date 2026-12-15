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
| `game_get_planet_diagnostics` | optional `previous` cursor | Inventory, motion peaks, work and balances at a committed sample, with cursor continuity. |
| `game_screenshot` | none | Local PNG and metadata of that submitted frame. |
| `game_start_planet` | `seed`, `surfaceRefinements` (0, 1 or 2), `stepCount`, `targetStep`, optional `mixingAmplitude` (number from 0 to 1) | Start a new four-shell run with 200, 800 or 3200 initial volumes. |
| `game_save_planet` | optional `slot` | Save the committed boundary observed at acceptance. |
| `game_load_planet` | optional `slot` | Open an archived boundary in a new paused run. Available before starting a planet and while a run is active. |
| `game_advance` | `runIdentity`, `revision`, `steps` | Request a positive number of main steps, capped at the end of Deep Time. |
| `game_run_to` | `targetStep` | Request an absolute main step in the current run. |
| `game_pause` | none | Stop at a committed boundary. |
| `game_resume` | none | Continue toward the retained target. |
| `game_enter_day_time` | none | Enter Day Time explicitly at any paused Deep Time epoch. |
| `game_return_to_deep_time` | none | Return from paused Day Time to Deep Time at the current exact clock. |
| `game_advance_day_time` | `runIdentity`, `revision`, `numerator`, `denominator` | Request one positive rational interval in seconds. |
| `game_set_view` | one or more view properties below | Edit the shared player view. |
| `game_set_local_view` | one local view action below | Enter, leave or edit the native terrain view. |
| `game_query_local` | optional `screen` or `voxelCoordinates` | Inspect native terrain without editing the view. |
| `game_query` | `positionMeters: [x,y,z]`, `screen: [x,y]` or neither for the current selection, optional `halfWidthMeters` and `radiusMeters` | Read a site, its current owner’s work and optionally its surrounding cube or sphere. A retained selection can also track a moving volume. |

Successful commands return a state observation. Poll `game_get_state` until the requested
boundary is confirmed. Supply the observed `runIdentity` and `revision` on relative advances
so that retries and pipelined requests cannot advance twice from the same observation.
Never infer completion from an accepted command, an image, or the passage of wall time.

`stepCount` specifies the number of main intervals over all of Deep Time.
For example, `"14415511680000000"` gives 10 s per interval. This count exceeds
the exact JSON integer input range above, so send it as a decimal string.
The desktop defaults to that count and 800 initial volumes
(`surfaceRefinements: 1`). The player can choose another count or resolution.
The socket requires both inputs. `targetStep` specifies the absolute destination
and `steps` requests a relative advance. The solver chooses any necessary
substeps within each interval.

The dimensionless `mixingAmplitude` defaults to 0.01. Set it to 0 for an unmixed
planet at the selected resolution. Both `0` and `-0` start a run with amplitude `0`.
The amplitude specifies the initial composition together with the seed and stays
fixed for the run, including after saving and loading. The desktop new-planet form
uses the same input.

## Reading confirmed diagnostics

1. Discover the selected game instance and verify that `tools/list` includes
   `game_get_planet_diagnostics`. Keep each cursor on the same unique instance
   and discard it when changing or restarting the process.
2. Call the tool with `{}` to read the current committed sample. When
   `worldAvailable` is true, save the returned `cursor` locally. Send that whole
   object as `previous` on the next read. It contains `runIdentity`, `revision`
   and `timeMode`. A malformed cursor is a tool error. A well-formed cursor
   without continuity returns a structured gap and the available readings.
3. For a contiguous trace, start the run with `targetStep: "0"` and wait for a
   paused boundary. Advance one Deep Time step with `game_advance`, or request
   one exact rational interval with `game_advance_day_time`. Wait for the
   requested boundary to be committed and paused before issuing the next
   advance. Read diagnostics with the previous cursor and consume the interval
   once when `continuity.status` is `adjacent`. `unchanged` repeats the same
   boundary and can return the same interval. A first read with a world and
   no cursor is `untracked`.

A gap gives a reason. `noWorld` omits the cursor, configuration, physical time
and inventory. `runChanged` includes starting a new run or loading a saved
boundary. `timeModeChanged` includes entry to Day Time at the same revision and
elapsed time. `cursorAhead` identifies a future revision within the run and
mode. `noConfirmedInterval` means the cursor precedes the sample and there is
no retained interval to link them. `revisionsSkipped` means the supplied
cursor precedes the start of the latest interval. After a gap with an
available world, use the returned cursor to start a new contiguous segment.
The socket retains no cursor or subscription per client.

`configuration` records the seed, refinement setting, number of Deep Time steps,
mixing amplitude, `initializationVersion`, `simulationVersion` and initial owner count.
`instant` gives the main step, exact elapsed seconds and inventory at that boundary.
The available inventory groups use the following scopes.

| Group | Scope and units |
| --- | --- |
| `material` | S01 committed material owners across the planet. Component masses and the total are in kilograms, internal energy in joules and linear momentum in kg·m/s. `componentMasses` is ordered by the same component keys as `game_query` (2 iron, 3 forsterite). |
| `resolvedMotion` | Whole-planet `kineticEnergyJoules` and `angularMomentumKilogramMetersSquaredPerSecond` about `angularMomentumOriginMeters: [0,0,0]`, including motion within volumes. |
| `homogeneousMotion` | Same integrals for a sample without spatial gradients. Unavailable when gradients are present. |
| `motion` | Independent maxima across material owners. `meanVelocityMetersPerSecond` and `cornerVelocityMetersPerSecond` use m/s. `pressureAccelerationMetersPerSecondSquared`, `gravityAccelerationMetersPerSecondSquared` and `resultantAccelerationMetersPerSecondSquared` use m/s². |
| `thermodynamics` | Range of the S04 estimates in committed occupied volumes, in kelvin and pascals. The extremes span the covered owners. The mean weights each owner by its S01 mass. `liquidMassFraction` divides the summed estimated liquid mass by `coveredMassKilograms`, the total S01 mass. The available group covers the complete material inventory. `measurementOrExtrapolation` is unavailable because the committed column lacks source-range classification for the estimates. |
| `gravitationalPotentialEnergy` | Signed S05 numerical estimate in joules, including self energy and each unordered source pair once. The committed summary carries no global error estimate. |

Each maximum in `instant.inventory.motion` identifies the `point` with the largest
scalar `magnitude` and reports its `centroidMeters` and the corresponding `vector`
as XYZ arrays. The corner velocity maximum also gives the `corner` index and
`cornerMeters` position. Positions are in metres. The vector and its magnitude
share the units listed above.

An available `lastInterval` carries complete `start` and `end` boundaries
using the same exact time strings as `game_get_state`. It can cover the latest
interval even when earlier revisions were skipped. At initialization, after
restoration and immediately after entry to Day Time, it is unavailable with
`initialBoundary`, `restoredBoundary` or `dayTimeBoundary` respectively. A
missing interval at a later boundary reports `noConfirmedInterval`.

`lastInterval.endpointBalance` reports the final inventory minus the original
inventory over the entire planet, including any repartition. It covers component
mass, internal and resolved kinetic energy, linear momentum and angular momentum.
The scope is `wholePlanetMaterialEndpoints` if either endpoint has gradients,
otherwise `wholePlanetHomogeneousMaterialEndpoints`. A failed comparison reports
`materialEndpointReductionFailed`.

`lastInterval.gravitationalPotentialEnergyChange` reports the signed difference
of the two whole-planet S05 estimates in `joules`. It includes motion and any
remap. Its `remapAllowanceJoules` applies only to the
[S05 partition comparison](planet-adaptation.md) before motion and is otherwise
`null`. It gives no uncertainty bound on the physical energy change.

`lastInterval.motion` covers the accepted root after any initial spatial repair.
Compare the exact `durationSeconds` with `coveredSeconds` (a JSON number in
seconds) and `substeps` with `execution.acceptedIntervals`. It also reports
`rejectedSubsteps`, `shortestSubstepSeconds`, `longestSubstepSeconds` and
`maximumRelativeError`. The group includes the following measurements.

| Field | Physical support |
| --- | --- |
| `centerOfMassDisplacementMeters` | XYZ vector in metres, final center of mass minus initial center of mass over the published interval, or `null` if unavailable. |
| `maximumCornerDisplacement` | Largest straight-line distance between matched material corners over the root. Reports the final `point` and `corner`, XYZ positions `startMeters` and `endMeters`, and scalar `distanceMeters` in metres. Unavailable with `noMatchedCorners` if correspondence is lost. |
| `work` | Signed `pressureWorkJoules` and `gravityWorkJoules`, vector `pressureImpulseKilogramMetersPerSecond` and `gravityImpulseKilogramMetersPerSecond`. The sums `absolutePressureWorkJoules` and `absoluteGravityWorkJoules` take the magnitude of each owner's integrated work before summing. |
| `balance` | Changes in internal, kinetic and potential energy, total energy residual, exchange scale and allowance, linear and angular momentum residuals and center-of-mass residual from the accepted motion calculation. |

Let P and G be `work.absolutePressureWorkJoules` and `work.absoluteGravityWorkJoules`.
The [exchange scale](motion-monitor.md#work-and-balance) E in `balance.energyExchangeJoules`
satisfies `P ≤ E ≤ max(P, G)`. Removing common translation can reduce gravity's contribution.
MCP omits each owner's S05 load impulse. The reported `gravityImpulseKilogramMetersPerSecond`
includes the effects of shared vertices and cannot substitute for that load.

When P or G is positive, `balance.energyAllowanceJoules` equals `0.001 × E` exactly
in binary64. The [work tolerance](../@simulation/src/motion-balance/constant/BalanceAccuracy.hpp) is
independent of the [integration limit and observed maximum](motion-precision.md#independent-limits).
When both sums vanish, the allowance covers endpoint storage rounding. In either case
the magnitude of `balance.energyResidualJoules` must stay within that allowance.

Separate contact transfers and individual subinterval balances are unavailable
with `evidenceNotRetained`. The external work mechanism is inactive. The report
has no attained spatial error estimate. Unavailable groups omit numeric fields.
See [motion measurements](motion-monitor.md) for signs, precision, coverage and
a reproducible comparison at a selected site.

`lastInterval.execution` contains the root execution counters, including
accepted calculation groups per interval, repeated passes, subdivisions,
spatial repairs and deferred refinement requests. `materialVolumesBefore` and
`materialVolumesAfter` count endpoint owners. A deferred refinement count
records postponed requests. Assessing the remaining physical error requires
an error estimate at the relevant spatial scale. Counts and byte quantities
in this tool use decimal strings. The diagnostic only observes confirmed
state and provides evidence for investigation.

### Interpreting a read

- In an isolated run with unchanged component masses, the whole-planet iron
  mass stays constant even as the iron moves between locations. A zero total
  impulse also permits opposing local impulses.
- At step 0, `lastInterval.availability` is `unavailable` with
  `reason: "initialBoundary"`. The initial inventory is already available.
  The first committed physical interval can be read after advancing once.
- A separate synthetic balance control sets one owner's internal energy to
  2⁶⁰ J and changes another owner's internal energy from 32 J to 40 J with no
  work or transfer. The whole-planet totals round to the same binary64 value,
  while the endpoint comparison detects **+8 J**. The unexplained energy
  change is a balance error in that control. The control runs outside the game.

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

### Motion at a site

Occupied readings give the following vectors in the planet frame.

| Field | Physical support |
| --- | --- |
| `velocityMetersPerSecond` | Local momentum density divided by local density at the probe, when defined. |
| `meanVelocityMetersPerSecond` | The owner's integrated momentum divided by its mass. |
| `linearMomentumKilogramMetersPerSecond` | Integrated momentum of the containing material volume. |
| `pressureAccelerationMetersPerSecondSquared`, `gravityAccelerationMetersPerSecondSquared` | Mean corner accelerations from the two parts of the S10 endpoint calculation. |
| `resultantAccelerationMetersPerSecondSquared` | Vector sum of those two S10 contributions. The S05 probe remains `accelerationMetersPerSecondSquared`. |

For an occupied site, `game_query.lastIntervalWork` gives the two signed work
integrals and both impulses for the current `point` between `start` and `end`.
A boundary without accepted work reports `noConfirmedMotion`. A vacuum site
omits this group.

`game_set_view` records the site and its material owner from the same snapshot,
even if the worker publishes a new revision before the edit finishes. Camera and
layer changes preserve this origin. A pick in vacuum has no material owner to track.

With a retained globe or cut selection, call `game_query` without coordinates.
When a material origin is recorded, `trackedMaterial` follows that volume from
selection to the current revision, even if the site is now empty. It reports
`components` and the centroid, volume and temperature at `start` and `end`.
`trackedMaterial.displacementMeters` is the XYZ vector in metres from the
starting centroid to the ending centroid. `volumeChangeCubicMeters` and
`temperatureChangeKelvin` are scalar differences, end minus start.
A lost correspondence reports `materialOwnerChanged`. Presented frames with
that retained selection also carry the comparison. The site in `reading` stays
fixed. Check its `point` before associating its work with the tracked volume.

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
| `massKilograms`, `internalEnergyJoules`, `linearMomentumKilogramMetersPerSecond` | Integrals of the conserved fields over those intersections. |
| `occupiedMeanDensityKilogramsPerCubicMeter` | Mass divided by occupied volume. |
| `massWeightedTemperatureKelvin` | Local equilibrium temperatures weighted by the mass inside the cube. |
| `volumeWeightedPressurePascals` | Local equilibrium pressures weighted by the occupied volume inside the cube. |
| `liquidMassKilograms`, `liquidMassPercent` | Integrated liquid mass and its percentage of total mass. |
| `components` | Intersected mass and mass fraction for each component, with solid and liquid masses when available. |
| `contributions` | `point` indices in this revision, with `occupiedCubicMeters` and `fractionOfPoint` for each intersected volume. `fractionOfPoint` divides by that point's full geometric volume. |

A cube wholly in vacuum has zero occupied volume, mass, internal energy, momentum and
liquid mass. Its component and contribution lists are empty. Material density, temperature,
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

### Historical S09h control

These measurements at `f04530e1` and `6fa80db2` predate S10 motion and the
S07 and S08 initialization changes. The XYZ positions and owner indices below
belong to those builds. The headless MCP check ran seed 42 from 800 initial
volumes to step 5 of 16. Revision 6 retains 802 volumes at `45048474000000000 s`.
It reads each fixed XYZ through the native query, opens the production cut through
the interface and checks the same positions while local terrain is active. The local view's ray crosses the exterior of that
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

# In the historical candidate checkout at 6fa80db2
mise run build
python3 @app/test/planet/verify_spatial_interaction.py \
    .out/app/derivean .out/509-planet-check \
    --baseline /absolute/path/to/0f2cd844/.out/509-baseline/receipt.json
```

## View properties

Use `longitudeRadians`, `latitudeRadians`, `zoom`, `inspectorVisible`, `daylight` (initially true),
`section` (boolean), `sectionAngleRadians`, `sectionZoom` and `layer` (`iron`, `temperature`, `pressure`,
`density`, `liquid`, `gravity`, `pressureAcceleration`, `gravityAcceleration`,
`resultantAcceleration` or `speed`). The three acceleration layers show magnitudes
of the S10 owner vectors. The speed layer shows the magnitude of the owner's
mass-weighted mean velocity. Pick with `screen: [x,y]` normalized from the top left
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

The desktop [Play action](architecture.md#desktop-lifecycle) enters flight
automatically on the default planet. While Play is preparing the first view,
both `game_set_view` and `game_set_local_view` reject changes even if the first
snapshot is available. Restore a minimized game window to let it prepare that
view. Starting a planet over the socket leaves the globe available for selection.
Use `game_set_view` to select a site on the globe or cut. Call
`game_set_local_view` with exactly one action.

| Argument | Action |
| --- | --- |
| `enabled` | `true` enters at the retained site. `false` restores the previous globe or cut. |
| `flight` | `true` starts perspective flight at the selected surface. `false` returns to the globe or cut. |
| `lookRadians` | Turn right and up by the two signed angles. |
| `speedDoublings` | Change the flight speed by a power of two. |
| `flySeconds` | Fly for the signed forward, right and outward durations. See [flight controls](voxel-view.md#local-control). |
| `flyToSurface` | Use `"crosshair"` in flight or `"map"` to confirm the visible surface selection on the open observer map. |
| `positionMeters` | Enter at a fixed planet XYZ position in meters. |
| `orbitRadians` | Rotate by `[horizontal, vertical]` radians around the local focus. |
| `zoomFactor` | Magnify the orthographic view by a positive factor. Values above one show a smaller span. |
| `panMeters` | Move the local focus by `[right, up]` meters in the camera plane. |
| `daylight` | Enable or disable direct sunlight for the local view. |
| `screen` | Select the native voxel at normalized viewport coordinates. |

### Flying to a surface

**Play** and **Fly [F]** face the horizon with the inspector closed.
A socket request with `flight: true` aims at the selected site and inherits
the requested inspector visibility. Both use the same camera projection.
Without a panel the viewport covers the entire drawable. The inspector and
guide reserve space when open. Use the submitted `viewport` for image pixels.

In free flight **Shift + left click** uses the crosshair. The sight is centered
inside the drawable planet viewport, with the center left clear. At even widths or
heights the optical axis falls between pixel centers. The
[submitted perspective](../@app/src/planet/service/PlanetSurfaceFlight.cpp)
supplies the continuous ray through `[0.5, 0.5]` from the near to the far plane.
Open the inspector with **I** to release the pointer and click a drawable
pixel for inspection. Closing the panel resumes mouse look immediately.

**Tab** opens the [observer map](observer-map.md). Select a visible surface
on the globe and choose **Fly here** to confirm that map ray. From orthographic
terrain this starts a player flight at 12 m/s with the local horizon where
available. An existing flight keeps its speed and horizon preference.
**Tab** or **Esc** without confirmation resumes the previous view. Returning to
flight closes the flight inspector. The map keeps its own selection and inspector.
A section or a selection below the surface cannot provide a destination.
A queued cut or
new pick revokes the previous marker immediately. Close the guide before
requesting a destination from either input path. If the viewport or display
scale changes, both commands reject the request until the new image appears.
Try again on that image. Both confirmations keep the original run, revision,
sample time, submitted frame number and ray.
The [first physical crossing](surface-height.md#ray-and-contact-ownership)
must still be the visible entry from the new eye. The [camera clearance
check](voxel-collision.md) uses the matter boundary even over liquid.
A flight needs no supporting floor and creates no character or simulation input.

Use `game_set_local_view` with `{"flyToSurface":"crosshair"}` or
`{"flyToSurface":"map"}`. The current submitted image supplies the target
even when another view has already been prepared. Headless callers must
first submit the intended image with `game_screenshot`. In a window wait
for `game_get_state.presented` to show the intended view. An unavailable or
obsolete source, an empty ray or an invalid approach returns a tool error.

On admission, `game_get_state.surfaceFlight` describes the latest request.
Match its decimal `requestNumber`, source `frameNumber`, `runIdentity` and
`revision`. It includes the ray's `originMeters` and `direction`, the first
physical `positionMeters` and the proposed `eyeMeters`. A later request
supersedes the previous one, including during preparation. Leaving the view
or replacing the run clears its receipt.

| Phase | Meaning |
| --- | --- |
| `pending` | The existing stream is preparing the target. The original view stays active. |
| `prepared` | The matching native geometry, appearance and Jolt collision passed clearance, visibility and drawable budget checks. Headless callers now use `game_screenshot` to submit the destination. |
| `presented` | The destination image and flight camera were published together. Flight can continue at the retained speed. |
| `rejected` | The camera did not switch. Read `error` for the reason. |

[Submission](../@app/src/desktop/fn/DrawDesktop.cpp) admits the prepared
handle and checks the physical snapshot once, just before acquiring the
[SDL swapchain image](credits.md#third-party-libraries--fonts). A commit
before this check invalidates the target. A later commit belongs to the
next frame. Only successful submission at the intended size installs the
camera. An unavailable or stretched frame retries with fresh authorization.
The desktop consumes held-key time while waiting and starts the next
movement interval at successful submission. A key release queued during
the wait still clears its axis without adding travel. Shift follows the
keyboard event queue across map visits until release or focus loss.

A new physical revision checks the current eye even if no key is held or
the observer just returned from the map. A confirmed collision restores the
underlying globe or section and explains the interruption in the HUD and
`game_get_state.flightError`. Select a new surface to fly again. Missing
native coverage alone keeps the flight active and clearance is checked again
as the stream catches up. The [revision check](../@app/test/flight-selection/CheckFlightRevision.cpp)
starts 0.5 m above seed 43 and verifies an exit ray from inside matter at
50 s, both in flight and across a visit to the map. Conversely, when the
surface recedes (seed 42), a new eye can be clear in the current physical
sample but inside the old image. Omit only the conflicting geometry and
retain the current camera. The local view reports the requested revision,
`pending` or `failed` and any error until coverage recovers. Compatible
older geometry remains visible as `stale`.

A [display page](../@app/test/flight-selection/CheckFlightPages.cpp) can
extend closer than the physical face. For example, a box 37.109375 mm
to one side can project a voxel face 23.4375 mm in front of the eye.
If such a page could reach the eye before Jolt covers it, omit the terrain
temporarily. The same rule applies to a previous revision and to a restored
map camera. Once the native window covers the eye, a confirmed hit ends
the flight and a clear eye can move away.

The [socket check](../@app/test/mcp/verify_surface_flight.py) uses seed 42,
200 initial volumes and step zero. It climbs 8,388,608 m, captures the
downward view, queues a turn skyward without submitting it, then requests
the displayed target. It compares the S01 crossing, Jolt contact and eye
and climbs another 0.25 m. A second jump from 1.75 m off the surface
returns to the same eye. A submitted sky view must reject the next request.
The test holds the same paused boundary throughout.

### Reading local terrain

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
