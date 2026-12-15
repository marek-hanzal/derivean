# Local voxel view

[The camera](../@engine/src/voxel-view/fn/VoxelView.hpp) opens at an actual S09
surface point. A selected occupied point in a section resolves its local surface
through the same S09 zero-depth query. The application retains the entire
globe or section view while the local camera is active. The anchor stays at its
selected planet XYZ between frames. The view and its floating origin are
derived data. Opening, panning and closing the camera leave the physical world
and clock alone.

The orthographic view orbits the focus in a basis fixed at the selected site.
Screen right at zero azimuth starts at planet +X projected onto the tangent
plane. Where the absolute X component of the radial unit vector exceeds
1/√2, use +Y as the tangent reference. Near either Z pole this gives a
stable basis without a longitude. Azimuth turns around the radial
direction. Elevation goes from directly below
to directly above, and zero shows the site from the side. Pan moves the focus
in metres along the current camera right and up. Zoom changes the span of the
longer viewport side between 0.25 and 4 m. The initial span is 2 m and the
initial elevation is 60°. The shorter side has the same physical
pixel scale. Draw and query use a 4 m deep volume centered on the focus. The
local view uses the native 0.125 m grid for its entire range.

The projection origin is a working translation in planet XYZ. By default it
is the lower corner in each axis of the metre containing the focus. Rebase points
in double precision before forming clip coordinates. The renderer uses clip
X and Y in [−1, 1] with +Y up, and depth in [0, 1] increasing away from the
camera. Pick rays start on the near plane and stop at the far plane. The pixel
origin is top left. Sample pixel centers with ((column + 0.5) / width,
(row + 0.5) / height). Use the exact projection and viewport of the submitted
image for picks. The finite ray goes to the same [Jolt collision snapshot](voxel-collision.md)
published alongside the image geometry. The first face it intersects supplies
the native voxel identity and contact. A missing snapshot returns unavailable.
A separate support query determines whether matter can bear load.

In a side view, the near and far planes can leave a visible upper or lower
edge where exposed voxel faces continue beyond the viewing volume. Those
edges mark the camera's limits, and a pick can only hit an actual exposed
voxel face along the finite ray segment, including at either endpoint.

Supply the conservative axis-aligned bounds of the viewing volume to the
region stream. Native geometry and selection share that volume. Region
generation must also read the neighboring cells needed to decide whether
faces at a region boundary are exposed.

## Perspective flight

Choose **Play** for the default planet. From the globe or a cut, choose
**Fly** or press **F** to start above the selection or the center of the
view. Entry requires a zero-depth surface crossing. **Esc** closes the
open panel or map first. In free flight it restores the original globe
or cut, selection and inspector preference. **V** still opens the
orthographic inspection described above from the globe or a cut.

| Control | Effect |
| --- | --- |
| Mouse | Look around immediately. Each relative mouse unit turns the view by 0.0025 radians. |
| W / S | Travel along / opposite the viewing direction. |
| A / D | Strafe left / right. |
| Space / either Ctrl | Rise / descend along the local vertical, radial away from the entry plane. |
| Wheel | Two notches double or halve cruise speed. Fractional notches work too. |
| Hold Shift | Fly at 6.25 times cruise speed, up to the speed limit. |
| Shift + left click | Fly to the surface under the submitted center crosshair. |
| Tab | Open the map or return to flight. |
| I | Open or close the inspector. Click in the view to inspect a pixel. |
| F1 | Open or close help. |

Play and Fly start at 12 m/s. Holding Shift raises that to 75 m/s.
The precise MCP entry starts at 1 m/s. All three use the V5 cruise
range of 1/64 to 1,048,576 m/s. From 12 m/s, 20 notches down reach
the lower limit and 33 up reach the upper limit.

The desktop reuses the controls from `terrain-v4-before-math-rework`.
[Surface input](https://github.com/marek-hanzal/derivean/blob/terrain-v4-before-math-rework/@app/src/planet-surface-input/fn/HandlePlanetSurfaceInput.cpp#L52-L63)
sets mouse sensitivity and wheel direction.
[readPlanetSurfaceMotion](https://github.com/marek-hanzal/derivean/blob/terrain-v4-before-math-rework/@app/src/planet-surface-input/fn/HandlePlanetSurfaceInput.cpp#L138-L152)
subtracts opposing held keys and treats both Ctrl keys as a single descent.
[Flight speed](https://github.com/marek-hanzal/derivean/blob/terrain-v4-before-math-rework/@engine/src/surface-flight-speed/fn/SurfaceFlightSpeed.hpp#L15-L30)
multiplies cruise speed by 2 raised to half the signed notch count.
Shift uses the [near-surface speed ratio](https://github.com/marek-hanzal/derivean/blob/terrain-v4-before-math-rework/@engine/src/surface-explorer/constant/SurfaceExplorerSettings.hpp#L8-L9)
of 75/12 at all elevations. It scales the collision-checked travel distance for the
held interval and preserves the wheel setting. Simultaneous controls add
their direction vectors and cap the resulting magnitude at one. Looking
straight down aligns W with Ctrl. Opposite directions cancel. A positive
pitch looks up and stops at the zenith. A negative pitch stops at the
nadir. Turning at either limit changes the horizontal heading retained
for the next pitch change.

[Desktop controls](../@app/src/input/flight/fn/FlightControls.cpp) use
SDL keyboard and mouse event timestamps and the same monotonic nanosecond
clock between events. Each interval contributes at most 100 ms so a stall
cannot send the camera through a long unobserved flight. Pause and a busy
simulation worker leave these controls available. The desktop releases
the pointer and clears held movement on focus loss, when opening the
map, inspector or a modal, and when editing text. Key repeat cannot
restart movement. Returning to focused free flight captures the pointer
automatically. Motion from before that capture cannot turn the camera.
Tab opens the [observer map](observer-map.md)
at the last submitted eye and direction. Returning keeps the displayed
position, heading, pitch and speed. The [map](../@app/src/planet/service/PlanetMap.cpp)
stores just the camera for a rapid reopen. Terrain preparation can
finish while the map is open.

Inspecting the map never moves that eye. Replacing the run or restoring
an archive discards the flight. A newer revision of the same run keeps the
requested eye in planet XYZ. These actions have no physical inputs.
See [SDL input and GPU conventions](credits.md#third-party-libraries--fonts).

### Motion and precision

[FlightState](../@engine/src/camera/schema/FlightState.hpp) stores a
binary64 eye in metres, a radial unit vector, a horizontal right axis,
pitch and speed. The eye starts 1.5 m from the zero-depth crossing along
the S09b viewing axis. Play and Fly start with the player looking ahead,
0.035 radians below the local horizontal as in V4. The MCP flight command
aims at the selected crossing. Returning from the map preserves the pose.
The radial direction defines the navigation frame only. Neither the radius
nor the equal-volume sphere measures terrain clearance. The physical
intersection comes from a ray through the committed matter.

For a motion of duration T, let the initial radius be r, the climb rate
be v and the horizontal speed be u. In a plane through the center of mass
the traveled angle is the integral of u/(r + vt). At constant radius that
is uT/r. Otherwise it is (uT/r) log1p(q)/q where q = vT/r. Rotate the
radial vector and the in-plane component of the right axis through that
angle. The perpendicular component is fixed. The resulting frame crosses
either Z pole without evaluating a longitude. Project the right axis back
into the tangent plane after turns to remove accumulated roundoff.
Crossing the center has no defined radial frame and is rejected.

The eye's distance from the XYZ origin and each individual motion are
limited to 2³⁰ m. Even there the spacing of binary64 coordinates is at
most 2⁻²² m. This is less than 1/256 of a pixel at 0.125 m depth and
2,160 rows. These bounds describe navigation. They do not constrain the
underlying matter.

### Local horizon in player flight

On a large planar face the radius can differ visibly from the surface
normal. Looking around with radial up then tilts the visible edge in
opposite directions half a turn apart. [Player entry](../@engine/src/camera/fn/FlightHorizon.cpp)
uses the unique outward normal of the selected S01 face. Play turns
60° right before the first frame. Manual Fly keeps the entry heading.

The following are viewing limits. At the face centroid the normal must
be within 5° of radial up to exclude steep faces. At the eye the limit
is 45° so the normal is at least as radial as it is lateral. The site
must be at least 10 km from every edge. At that distance a 1.5 m eye
height subtends about 0.27 pixels at the center of a 2,160-row image
with a 62° vertical field. Small faces, ridges, ambiguous crossings
and walls retain radial up. Native voxel steps never set the horizon.

Let R be one quarter of the smaller of the edge clearance and the site
radius. Keep the face normal up to R/16 from the site. Between R/16
and R normalize the blend of that normal and radial up, with radial
weight t²(3 − 2t) for fractional progress t across the interval. This
returns to radial up well before an edge, with zero blend slope at both
ends. The reference stays fixed through turns, map inspection and sample
updates. Terrain can move relative to it.

The shortest rotation from radial up to the resulting vertical carries
the stored right axis into the displayed frame. W and D use displayed
forward and right. Space and Ctrl use the same local vertical as pitch,
so W and Space cancel at nadir. Resolve the combined motion into radial
and tangent travel at the start of each collision-checked arc.
Every player arrival by crosshair or map checks the destination face
afresh and preserves the selected ray, even after a ridge required
radial up. Targeted MCP flights keep radial up throughout. At vertical
pitch the previous right axis supplies the missing heading.

To check the visible horizon, [the selection test](../@app/test/flight-selection/CheckFlightAim.cpp)
starts on the +X side of seed 42 at refinement 0. For a full turn in
45° increments, rays at the left, center and right of the expected
horizon row must all be tangent to the physical plane. [The motion
test](../@engine/test/flight-camera/CheckFlightHorizon.cpp) checks
small and sloped faces, vertical cancellation and the transition
back to radial flight.

### Projection and picking

[FlightView](../@engine/src/camera/schema/FlightView.hpp) binds the
submitted eye, axes, speed, working origin, drawable rectangle and
perspective parameters to the retained run, revision and exact sample time.
Motion, turns and drawable size take effect independently of loading.
The renderer projects the available terrain of one committed sample
through the current camera at the full field of view. Missing regions
can be empty until their geometry arrives. Before the first terrain
publication the camera still has a pose and projection. An uncovered
ray cannot claim a native selection, collision or verified support.
Desktop picks use the pixel density, viewport and camera of the
submitted image. Preparing a layout alone leaves that image available
for inspection. An SDL size or density event cancels the current press
and blocks picks until the replacement image is submitted. The crosshair
also requires the current viewport and density to match the submission.

The working origin is the lower metre corner of the eye. Translate geometry
in binary64 before narrowing camera-relative coordinates. The vertical
field of view comes from the existing 62° engine camera. With tangent t of
the half angle, viewport aspect a and forward distance d, divide the
right and up components by dat and dt respectively. For continuous
viewport coordinates h and v from the top left, the unnormalized ray is
forward + (2h − 1)at right + (1 − 2v)t up. The pixel ray uses the center
of the drawable pixel after subtracting the viewport offset. On an even
axis the optical center lies between the two middle pixels.

The near distance n is 1/64 m. The far distance f is the larger of 2²⁸ m
and twice the eye's distance from the XYZ origin, covering the whole
initial planet from orbit. The reversed depth function is
n(f − d)/(d(f − n)). It gives 1 at n and 0 at f. With a binary32 depth
buffer the spacing at positive normal depth is at most 2⁻²³ times that
depth. Inverting the function bounds the forward distance change toward
the camera by 2⁻²³d. At 2,160 rows this is below 1/4,096 of the projected
pixel width 2dt/2160. The near and far endpoints of an oblique ray use
the same forward distances, so its physical length exceeds f − n.
The [camera checks](../@engine/test/flight-camera/CheckFlightCamera.cpp)
also compare a separate GLM view matrix, the native grid scale, two pole
crossings and changed working origins.

### Local control

After selecting a surface with `game_set_view`, send one action per
`game_set_local_view` call.

```json
{"flight":true}
```

`{"lookRadians":[0.1,0.2]}` turns right and up. `{"speedDoublings":3}`
multiplies speed by eight. `{"flySeconds":[0,0,0.125]}` climbs for one
eighth of a second. The three entries are signed forward, right and
outward durations. The largest absolute entry defines the interval.
Each fraction of that interval defines one input axis, with the same
combined speed cap as the desktop. `{"flight":false}` returns to the
previous view. The orthographic orbit, pan and magnification actions
remain separate.

`game_query_local` uses normalized screen coordinates, defaulting to
the optical center. The full flight ray can report a physical S01
intersection far outside the loaded voxel region. It makes no claim of
collision coverage or verified support there. Intersect the original
near-to-far ray with each published native region. Extend those boxes by
one voxel to include closed outer faces in a nonzero segment even for
grazing rays. Cast from the earliest entry to the last exit, both within
the collision query limits. Report contact distances from the original
near point. The optional `nativeRayMinimumDistanceMeters` and
`nativeRayMaximumDistanceMeters` delimit this segment. An uncovered part
of the original ray prevents claiming clearance from a miss. See
[flight selection checks](../@app/test/flight-selection/FlightSelectionTests.cpp)
in `derivean-flight-selection-tests`. In a window, compare
`presented.localTerrain.camera` and the captured viewport. The headless
query uses the completed CPU publication.

In flight the first S01 crossing, the native collision face and the visible
selection are independent results. The [shared ray query](../@app/src/planet/fn/LocalTerrainRay.cpp)
applies the composite pass's [reversed D32 comparisons](../@app/src/planet/fn/LocalTerrainVisibility.cpp). The
[voxel diagonal](voxel-grid.md#geometric-error) bounds spatial error.
On a grazing ray a small normal offset can shift the contact by many
cells along that ray. At a convex edge the first native step may even
belong to a different face of the same volume. Select the nearest step
of the first physical layer before comparing the crossing directions.
An entry can represent only an entry, and an exit only an exit. If the
near plane clips a native entrance, its exit can be the first native
wall. It then blocks a subsequent entrance of the same layer. The
[renderer](voxel-render.md) and CPU both require a candidate strictly
closer than the next opposite S01 crossing and any opposite step of this
layer. Equal stored depth at either limit keeps the exterior. A native
silhouette against vacuum needs no S01 crossing.

Whenever the ray crosses a physical surface, the cell must belong to the
first layer. A thin sheet can start within a diagonal and end beyond it.
The [local contact check](../@engine/src/voxel-grid/fn/ConnectedVolumePoints.cpp)
joins positive volume contributions only across a shared face with
positive area inside that cell. Detached pieces have no common owner.
A projected material from another cell contributes no proof unless its
source also occupies the hit cell.

The [screen pick](../@app/src/planet/fn/LocalTerrainInterface.cpp) reads
the submitted native face's atlas slot. The connected sources must include
the first crossing's point or the submitted triangle's unique coplanar
neighbour across an exterior edge. An ambiguous neighbour cannot. Without a match, the first S01
surface remains visible. When a native wall passes this check, the
inspector anchors the physical reading at that same first S01 crossing
even if the voxel face lies several cells ahead along the ray.

An occluded native contact remains a collision measurement. If the nearest
contact has a different source, the [Jolt collector](../@engine/src/voxel-collision/service/CollisionSnapshot.cpp)
checks the same segment again and accepts only faces of the first layer
before the next physical boundary. Distance, voxel coordinates and face
order break ties. The closest accepted wall must pass the orientation
test, including a check for opposite contacts tied at the stored depth.

The renderer draws the native window before the surface pages. At equal
D32 depth, strict `GREATER` keeps the first accepted fragment. The CPU
conservatively rejects the native pick if a page face of the same layer
ties that depth or lies closer to the eye, regardless of orientation.
Without a visible native face, an incomplete segment leaves the pick
unavailable. The full physical ray still reports the first surface and
its reading.

Before submission, [the renderer's budget check](../@render/src/voxel-render/fn/FitFlightTerrain.cpp)
uses the entire drawable size, including pixels outside the viewport.
If the voxel attachments cannot fit, the frame shows the committed S01
exterior alone. The native marker and selection are unavailable. Raw
collision and support readings remain available where the underlying
snapshot has a native window. Shrinking the drawable can use the retained
native product again.

On macOS, `python3 @app/test/planet/verify_flight.py` runs the production
socket checks in isolated profiles. Add `--poles` to cross both polar
axes at 1 m/s with native terrain, checking the position, heading,
first S01 surface and voxel pick at three stops per pole before the
physical continuation check. Add `--render` for image checks or
`--window` for the desktop. With Accessibility permission, `--fullscreen`
also expands and restores the private game window on macOS. The [window
checks](../@app/test/planet/flight_window.py) read submitted images during
each transition and compare the center pixel with the picked voxel's
emission at each settled size. The test samples the upper and lower image
at the horizon. With the camera looking straight down it checks a physical
intersection and a visible surface after climbing 8 m and 8,388,608 m.
A build drawing only the native window will fail that visibility check.
For a separate window pass, `python3 @app/test/planet/verify_flight_orbit.py`
starts from the same paused globe and records startup, motion acknowledgement,
time to presentation and screenshot readback for the two heights and return.
Use `--fullscreen` for the same route at full drawable size, `--inspector`
to compare a second pick on the narrower stage with S01, and `--daylight`
for a final look along the tangent under the current stellar light.

The flight and control runs use seed 42, refinement 1 and 10 s physical
steps. Only the flight run visits the surface. Compare the archived
physical bytes after the visit at 50 s (step 5) and again after both runs
advance to 60 s (step 6). Reload the 50 s archive, climb 8 m and return
to the original position and heading. A separate run with zero mixing
amplitude checks movement and turns while the worker is running.
