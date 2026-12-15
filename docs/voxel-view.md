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

From the globe or a cut, select a location and press **F**. The first
eye looks at the zero-depth crossing returned by the same S09 query as the
local view. If the site has no surface, entry fails without moving the
camera. **Esc** restores the globe or cut, including its selected point.
**V** still opens the orthographic inspection described above.

| Control | Effect |
| --- | --- |
| Hold the right mouse button over the world | Look around. Release to use the interface. |
| Shift while looking | Quarter sensitivity. A normal half turn takes 1,200 relative mouse units. |
| W / S | Travel along / opposite the viewing direction. |
| A / D | Strafe left / right. |
| E / Q | Rise / descend along the radius from the current center of mass. |
| Wheel over the world | Double or halve speed per notch. Fractional wheel changes work too. |

The initial speed is 1 m/s. Six steps down give 1/64 m/s, one eighth
of a native voxel per second. Twenty steps up give 1,048,576 m/s for
planetary travel. Simultaneous controls add their direction vectors and
cap the resulting magnitude at one. Looking straight down aligns W with
Q. Opposite directions cancel. A positive pitch looks up and stops at
the zenith. A negative pitch stops at the nadir. Turning at either limit
changes the horizontal heading retained for the next pitch change.

[Desktop controls](../@app/src/input/flight/fn/FlightControls.cpp) use
SDL keyboard and mouse event timestamps and the same monotonic nanosecond
clock between events. Each interval contributes at most 100 ms so a stall
cannot send the camera through a long unobserved flight. Pause and a busy
simulation worker leave these controls available. Changing focus, opening
a modal or editing text releases relative mode and clears held movement.
Key repeat cannot restart it. Tab opens the [observer map](observer-map.md)
at the last submitted eye and direction. Returning keeps the displayed
position, heading, pitch and speed. Even if a later move has already been
prepared, the [map return](../@app/src/planet/service/PlanetMap.cpp)
retains the submitted snapshot, coverage, native geometry and inspector
together. If the planet advances during the map, the first stale image
can still use that publication until the newer revision covers this eye.
The stream finishes an admitted revision at the same pose across repeated
Tab presses. A pending move or resize cannot replace the restored image
with an unsubmitted eye or a different pixel budget. Even equal fields of
view can request different detail at different resolutions. Speed belongs
to the controls even while the screen still shows an earlier position.

Inspecting the map never moves that eye. Replacing the run or restoring
an archive discards the flight. A newer revision of the same run keeps the
requested eye in planet XYZ. These actions have no physical inputs.
See [SDL input and GPU conventions](credits.md#third-party-libraries--fonts).

### Motion and precision

[FlightState](../@engine/src/camera/schema/FlightState.hpp) stores a
binary64 eye in metres, a radial unit vector, a horizontal right axis,
pitch and speed. At entry, the eye is 1.5 m from the chosen surface along
the S09b viewing axis. The first sight line passes through the selection.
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

Reversing an undrawn radial move reconstructs the eye twice. Rounding can
put the requested eye just across a region edge. For an unchanged run and
axes, the fallback comparison uses the largest XYZ length among the
submitted, intervening and requested eyes as the position scale. Each step
allows one subtraction per component, three products and two sums for the
squared norm, a square root, a reciprocal and a product for normalization,
a radius increment, a scale and a translation. This counts twelve roundings
even when the previous unit vector can be reused. With binary64 unit
roundoff `u = 2⁻⁵³`, budget two steps at `24u / (1 − 24u)` of that scale,
covering the product of the rounding factors since `(1 + u)²⁴ ≤ 1 / (1 − 24u)`.
This is about 17 nm at 6,371 km and at most 2.87 µm at the flight limit.
The comparison only decides whether to hold the exact submitted image.
The requested eye, region lookup and subsequent rays keep their full
precision. A replacement click or miss belongs to that same displayed
window and physical snapshot until a new one is submitted.

### Projection and picking

[FlightView](../@engine/src/camera/schema/FlightView.hpp) binds the
submitted eye, axes, speed, working origin, drawable rectangle and
perspective parameters to the retained run, revision and exact sample time.
A pending request can leave the preceding complete eye on screen. Its
viewport follows a drawable resize. Desktop picks use the pixel density,
viewport and camera of the submitted image. A pending resize or failed
submission leaves all three unchanged for mouse input.
The stream's native coverage and the requested pose stay separate until
the corresponding geometry is ready.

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
A foreground surface page of this layer also masks the pick. A matching
face wins depth ties because the renderer draws pages last. An opposite
face writes the strict depth limit. Without a visible native face, an
incomplete segment leaves the pick unavailable. The full physical ray
still reports the first surface and its reading.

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

The control process takes the same physical steps without visiting the
planet. Compare the archived physical bytes at step 5 of 16 and again at
step 6 after a flight. The test also reloads the step 5 archive, climbs
and returns to the initial view. A separate long run with zero mixing
amplitude allows movement and turns while the worker is still running.
