# Observer map

## Desktop ownership

[PlanetMap](../@app/src/planet/service/PlanetMap.cpp) opens the existing
[planet view](planet-view.md) over the [local view](voxel-view.md). The
first visit looks toward the center of mass from the observer's radial
direction at unit zoom. Longitude stays unchanged at a pole. The map has
its own inspector visibility, selection, zoom, layers, lighting and cut.
The local view retains its original globe or section for Esc. The map
swaps these view settings on each visit and holds no extra physical snapshot.
A new run, including a [restored archive](planet-restoration.md), discards
the map and local camera. The two view transitions issue no run commands.

[Tab](../@app/src/ui/service/DesktopKeyboard.cpp) switches views from a
local camera or its map. In setup and text inputs it continues focus traversal.
Help retains focus. Escape closes an editor or dialog first. On the map,
Escape, V and the return button all resume the original camera. The desktop
cancels the active drag and releases a held control outside the interface
before a keyboard transition. Pointer actions wait for a submitted image
of the new mode, including when help opens in the same event batch.
The inspector preference switches with the active view. Guide and inspector
changes update the input viewport before the next keyboard pan.
Until the next submission, a second Tab can reuse the returning camera
in the same visit. Starting a new visit or replacing the run clears this
pending camera. Each view retains its own unsubmitted depth text. The local
selection identity scopes the map text to one visit. A new local position
discards it while keeping the original section text. An ordinary globe
without a local observer already provides the map controls.

## Position and heading

The observer is a fixed planetary XYZ in metres and a unit forward vector.
The S09b orthographic camera uses the origin and direction of its central
near-plane ray from the submitted frame. Its floating origin and the selected
voxel are separate locations. The perspective camera supplies the eye
and forward direction of its submitted [flight view](voxel-view.md). The
return state retains its right axis, radial direction, pitch and speed,
including when a straight-down heading has no projected chevron.

[The HUD](../@app/src/ui/map/fn/MapPresentation.cpp) reads the snapshot,
[projection](planet-view.md#camera-cut-and-cursor) and drawable pixel rectangle
of the frame being submitted. The displayed revision belongs to that snapshot.
[The marker](../@app/src/planet/map/fn/MapMarker.cpp) queries the eye
against the current S01 inventory and reports an occupied eye. It does not
move the camera. On return the local stream requests the current revision
at the original site, with its usual [stale display contract](architecture.md#local-terrain-view).

For radial unit vector **r** from the current center of mass C to the eye,
trace from C + 2 B **r** toward C, where B is the enclosing radius used by
the globe camera. Starting at the globe clip distance keeps the ray local
even in high orbit. The turquoise ring identifies the outermost
[occupied boundary](surface-height.md#ray-and-contact-ownership) on this
half-ray. It marks a radial footprint, including for a camera inside matter.
A miss, an unresolved read or an eye at C supplies no footprint. On a
section only the section selection is shown. Outside the viewport or behind
a nearer crossing along the map camera ray the ring is hidden. Visibility
uses the same 128 binary64 epsilons times camera depth as the globe cursor.

Project **forward** − (**forward** · **r**) **r** on camera right and up.
The heading is atan2(right component, up component), clockwise from screen
up. If the screen length is at most 128 binary64 epsilons for a unit input,
omit the chevron. This bounds accumulated roundoff from normalization,
subtraction and dot products when looking radially or along the screen
normal. This annotation uses the existing [SDL3 and RmlUi](credits.md#third-party-libraries--fonts)
input, layout and transform support. It creates no material geometry.

## Explicit surface request

The white ring represents the inspected location. A pick or cut never moves
the camera. [requestMapSurfaceTarget](../@app/src/planet/map/fn/MapSurfaceTarget.cpp)
is a separate action on a submitted map image. Require a visible globe pick
on the current publication with an unmodified surface anchor. The request
contains the exact boundary (run, revision and clock), position in metres,
original ray and direction back into the free interval. Recheck the first
entry into matter and the same boundary at consumption. A different boundary
requires a fresh request even if XYZ happens to match. The approach direction
alone cannot certify free flight clearance, load support or a landing site.
[Fly here](planet-control.md#flying-to-a-surface) confirms this selection
through the same flight and publication checks as the crosshair.

## Checks

Build the standalone desktop suite and run
`.out/app/derivean-gpu-tests --only desktop`. The [input checks](../@app/test/map/MapDesktop.cpp)
use queued SDL keys, held controls, interrupted Shift + drag and a panned
side view. [Batched input checks](../@app/test/map/MapBatch.cpp) cover guide
width, the resumed pan scale and clearing both depth editors on a run change.
[Projection checks](../@app/test/map/MarkerChecks.cpp) compare polar and equatorial
positions with independent center picks and trace a gap between two layers. [Boundary checks](../@app/test/map/MapBoundary.cpp)
compare two seed 42 runs with 200 initial volumes and N = 14 415 511 680 000 000.
They compare the encoded physical state at 0, 10 and 20 s.
Fresh picks verify the current revision and the identity assigned when a
saved sample is decoded into a new run.
