# Inspecting a committed planet

## One source per frame

The [CPU view functions](../@engine/src/planet-view/fn/PlanetView.hpp) consume
a [Source](../@engine/src/planet-view/schema/Source.hpp) borrowed from one
retained [run snapshot](../@engine/src/planet-run/schema/Snapshot.hpp). Keep that
snapshot alive through projection, inspection and [drawing](../@render/src/globe/fn/DrawGlobe.hpp).
The caller attaches its run, revision, step and exact clock to the resulting
[frame](../@app/src/planet/schema/PlanetFrame.hpp). All functions are synchronous
reads. No call submits work to the physical graph or uses initialization settings.

The [source check](../@engine/src/planet-view/fn/PointValues.cpp) requires
the S05 field and [height reference](surface-height.md) to retain the very same
S01 fields. It checks column lengths and the occupied S04 volumes, internal
energies and component masses against those fields. Summing a split component
allows two binary64 machine epsilons times its mass for subtraction and addition
roundoff. The run owns the validated S04 and S05 solutions. The check cannot
validate a separately supplied temperature or force from these totals alone.

## Camera, cut and cursor

The [orthographic camera](../@engine/src/planet-view/fn/Camera.cpp) looks toward
the center of mass C. Longitude increases from +X toward +Y. Latitude increases
toward +Z. The default observer direction is (−3, −4, 0) normalized as in the
[S08 comparison](seeded-display.md). Screen right follows increasing longitude
even at a pole. Exact quarter turns use exact cardinal components so changing
longitude at a pole leaves the central ray on the same S01 contact.

Let B be the largest distance from C to any committed tetrahedron vertex.
The shorter viewport span is 2.2 B divided by zoom, with zoom from 0.25 to 32.
The front and back clip planes stay 2 B from C at all zoom levels. This is a
framing margin. Only the occupied geometry can produce a surface hit. Altering
the radius used to measure height leaves projection and picking unchanged.

In the planet viewport, normalized coordinates (x, y) run from the top left
to the bottom right. Use ((column + 0.5) / width, (row + 0.5) / height) to
sample a pixel center. For screen basis vectors **right** and **up** and
physical spans W and H in metres and image center O, the point on the image
plane is

`P = O + (x − 0.5) W right + (0.5 − y) H up`.

O equals C on the globe and on the full cut. At magnifications above one
the cut can pan within its plane. `Section.offsetMeters` gives O − C along
right and up. On a zoom change the shared control calls
[`adjustSectionZoom`](../@engine/src/planet-view/fn/SectionZoom.cpp) once.
For each axis keep `(site coordinate − offset) × zoom` constant so the
selected site stays under the same screen position. Returning to unit
zoom recenters the whole cut. Clicking elsewhere on an enlarged cut leaves
the camera fixed. The cut pick remembers its initial XYZ to distinguish
a click from a later move to C. A move to C or a new explicit XYZ target
centers the enlarged cut on that target. A depth traversal keeps its new
site at the screen coordinates it would have on the full cut.

- On the globe, [pick](../@engine/src/planet-view/fn/Select.cpp) traces from
  P + 2 B towardCamera along −towardCamera. A miss returns an error. The first
  [surface crossing](surface-height.md#ray-and-contact-ownership) selects the
  exposed material. Inspection keeps the ordered entries and exits of the ray.
- In a cut, pick P directly. It can be empty. At the projected center,
  canceling the pan can leave a tiny vector pointing in any direction.
  A screen pick within 64 binary64 machine epsilons times the larger of B
  and the distance of C from the origin selects C exactly. Inspection,
  depth and return to the surface then use screen up as the outward
  direction. Explicit XYZ inputs keep their original coordinates. The
  [section](../@engine/src/planet-view/fn/Project.cpp) uses the same plane
  and spans with the lower left as S01 origin. An exactly coincident face uses
  the first nonzero normal coordinate in X, Y, Z order as in S01 point ownership.
  On polygon edges, numerical clipping and raster edge ownership can differ
  from an exact point query. Compare interior pixel centers. Very thin polygons
  can collapse at display precision.
- Use `makeSection` to open or redirect a cut. On opening a cut through
  a selection, its radial line forms the vertical axis. At C the retained outward direction
  supplies this axis. Angle zero uses screen right projected onto the tangent
  plane, falling back to projected screen up when the first projection loses
  more than half its squared length. With no selection, angle zero follows
  the globe image plane. Picking within the cut preserves its axes and zoom.
  A subsequent turn rotates both axes about the selected radius, keeping
  its projection fixed. Resolve each axis vector into its parallel part
  and a perpendicular part v. Keep the parallel part and rotate v to
  `cos(angle change) v + sin(angle change) (axis × v)`. The starting axes
  and angle stay fixed for that turn, so returning to the starting angle
  restores both axes exactly. A new point outside the plane reopens the
  cut through that point. A pick near C can cancel the offset of a
  magnified cut. Test the distance to the plane in metres, allowing
  64 binary64 machine epsilons times the largest of B, the distance of C
  from the origin and the distance of the site from C. This bounds roundoff
  in the camera coordinates even when the remaining radius is tiny.
  Project the radial direction onto the starting plane before turning.
  Within that distance of C, use the retained outward direction if it
  lies in the starting plane, otherwise use screen up in that plane.
  Keep the same pivot throughout the turn, including at a quarter turn
  where the current plane might also contain the outward direction.
  Turning the cut keeps the selected XYZ fixed. Resetting `View.section`
  restores the globe camera.
- A marker must lie in the viewport, on the cut or visible past the nearest
  globe surface. Its projection allows 128 binary64 machine epsilons times the
  full camera depth for round trips through the screen basis. This tolerance
  affects only marker visibility.

## Fixed position, boundary and depth

A [selection](../@engine/src/planet-view/schema/Selection.hpp) retains XYZ
in the fixed planetary frame, in metres. A picked boundary also remembers
its ray and original intersection. On each [inspection](../@engine/src/planet-view/fn/Inspect.cpp)
a fresh crossing at exactly the retained anchor supplies the material on the
occupied side and zero depth only when the selected XYZ equals that anchor. This gives a one-sided surface reading even if
the rounded position falls in vacuum. A direct XYZ query always follows
[S01 point ownership](matter.md#precision-and-reproducibility). It can differ
at a contact. If the boundary moves away, the original XYZ remains fixed
and is read again, including when it becomes empty. After a depth change or
a lost anchor, the reading has no crossings. The original ray remains in the
selection for a possible return to the same exposed surface at depth zero.

Signed height uses the shared equal-volume reference at any position.
Measured depth in occupied matter follows the current connected interval
outward to its first exit. At the center, an explicit XYZ selection defaults
to +Z. A depth traversal retains the surface direction there. Vacuum has no
depth, material, phases or volume mean. Local gravity and signed height
remain defined. An empty S04 column leaves the inspector's state and liquid
share unavailable. Projection requires the complete column.

The `atDepth` control measures absolute distance inward from the retained
boundary toward C. A position selected inside a cut uses its outward radial
exit as the initial anchor. The anchor survives a traversal through a gap.
The control distance across a gap can therefore differ from the measured
depth in the next occupied interval. Reaching C accepts eight binary64
machine epsilons times the radius for roundoff from the boundary coordinates,
the reverse radial crossing and the two length evaluations. This affects
only the control endpoint. Negative input and travel past that range fail.

## What each field measures

Each cut polygon inherits one value from its containing S01 tetrahedron.
The [reading](../@engine/src/planet-view/schema/Reading.hpp) supplies that
index, the retained fields with its four corners, mass in kg and volume in m³.
Temperature, pressure, density, phase masses and internal energy come from
the [occupied S04 state](mixture.md). Iron and total liquid are percentages
of the entire tetrahedron mass. The gravity layer shows the norm of the
[S05 mass-weighted mean acceleration vector](gravity.md) for this same
volume. The separate local acceleration and potential come from
`gravityAt` at the exact XYZ, including in vacuum. A zero value is valid.

The [display windows](../@engine/src/planet-view/fn/PointValues.cpp) remain
fixed across seeds, steps, cuts and resolutions. Iron and pressure use the
S08 windows. The other windows cover the four-shell scenario and express
display choices. The numeric readings retain the full values beyond a color
endpoint. Daylight affects surface lighting only.

| Layer | Low | High | Unit |
| --- | ---: | ---: | --- |
| Iron | 29.75 | 30.25 | mass % |
| Temperature | 3000 | 5200 | K |
| Pressure | 0 | 160 × 10⁹ | Pa |
| Density | 3500 | 6500 | kg/m³ |
| Liquid | 0 | 100 | mass % |
| Mean gravity magnitude | 0 | 10 | m/s² |

## Reproducing a comparison

Start seed 42, four shells, refinement 1, eight steps, target zero. Read
S08 site A at (−2496000, 1872000, 2340000) m through
[planet control](planet-control.md). It belongs to volume 403. Expect
29.983510 mass % Fe, 4170.406 K and 84.048588 × 10⁹ Pa to the displayed
precision. Local gravity is 6.203146 m/s² and the magnitude of the volume
mean is 6.380589 m/s². Keep the site and switch between iron and gravity
in a cut at angle zero. Advance one step and check the new revision at
the same position. Repeat with seed 43. The iron share at step zero becomes
30.000526 mass % and the unchanged geometry and volume masses give the same
two gravity readings. See the [seeded checks](seeded-display.md) for the
independent 3200-volume comparison and spatial limitations.
