# Planet control over the local socket

Use [MCP control](architecture.md#mcp-control) for discovery, initialization and shutdown.
The same native tools are available through either bridge, in a window and with
`--mcp --headless`. A tool returns an object in `structuredContent` and the same JSON in
`content[0].text`. Tool errors have `isError: true`, an explanation and no readings.
Read `tools/list` on the selected instance. Unsupported keys are errors.

Use unsigned decimal strings without leading zeros for 64-bit inputs. Integer JSON numbers from 0 through
9007199254740991 are also accepted. All 64-bit outputs are decimal strings.
Times are exact reduced rational strings such as `"0"`, `"2855000000"` or `"1/128"`.
Ages are in Julian years. Vectors are arrays in planet X, Y, Z order.

## Native calls

| Tool | Arguments | Result |
| --- | --- | --- |
| `game_get_state` | none | Current state and last presented frame, if any. |
| `game_screenshot` | none | Local PNG and metadata of that submitted frame. |
| `game_start_planet` | `seed`, `surfaceRefinements` (number 0, 1 or 2), `stepCount`, `targetStep` | Start a new four-shell run at 200, 800 or 3200 volumes. |
| `game_advance` | `runIdentity`, `revision`, `steps` | Request a positive number of main steps, capped at the end of Deep Time. |
| `game_run_to` | `targetStep` | Request an absolute main step in the current run. |
| `game_pause` | none | Stop at a committed boundary. |
| `game_resume` | none | Continue toward the retained target. |
| `game_enter_day_time` | none | Enter Day Time explicitly at the final main step. |
| `game_advance_day_time` | `runIdentity`, `revision`, `numerator`, `denominator` | Request one positive rational interval in seconds. |
| `game_set_view` | one or more view properties below | Edit the shared player view. |
| `game_query` | `positionMeters: [x,y,z]`, `screen: [x,y]` or neither for the current selection | Read a single committed sample without changing the selection. |

Successful commands return a state observation. Poll `game_get_state` until the requested
boundary is confirmed. Supply the observed `runIdentity` and `revision` on relative advances
so that retries and pipelined requests cannot advance twice from the same observation.
Never infer completion from an accepted command, an image, or the passage of wall time.

## Observations

Before any run, state has exactly `worldAvailable: false`, `headless` and `inspectorVisible`.
The original screenshot keys are `path`, `width`, `height` and `inspectorVisible`.
An active request adds `runIdentity`, `seed`, `surfaceRefinements`, `stepCount`, `targetStep`
and `phase` (`initializing`, `running`, `pauseRequested`, `paused` or `failed`). Failures
include `error`. While no committed world exists, measurements and physical time are absent.

A committed state, query and rendered planet share the following top-level keys.
Compare them on the same instance before comparing readings.

- `runIdentity`, `revision`, `step`, `stepCount`, `timeMode` (`deepTime` or `dayTime`),
  `elapsedSeconds` and `ageYears` identify the committed sample.
- `worldAvailable` is true. `pointCount` counts actual material volumes.
  Record `seed` together with `initializationVersion`, the numeric mixing algorithm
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

## View properties

Use `longitudeRadians`, `latitudeRadians`, `zoom`, `inspectorVisible`, `daylight` (initially false),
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
