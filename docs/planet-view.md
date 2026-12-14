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
the [material column](../@engine/src/planet-run/service/MaterialColumn.hpp),
S05 field and [height reference](surface-height.md) to identify the same
immutable S01 fields. The material column verifies inventory and point
order when it is built. Identical counts, values and revision numbers can
belong to different inventories. A rebuilt spatial index can reuse the
column when it retains the same immutable S01 fields. Restoration
creates new bindings for S04 and S05 before publishing the replacement.
The view stores a position for later reads. Point indices are meaningful
within the result's retained inventory.

The [motion view](motion-view.md) adds four cut layers and retains a
separate observation of the selected material alongside the fixed XYZ.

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
depth, material, phases or owning-volume gravity mean. Local gravity and
signed height remain defined. A cube centered in vacuum can still
intersect matter. An empty S04 column leaves the inspector's state and liquid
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
endpoint. Daylight starts enabled. Switching it off hides the
[stellar disc](planetary-light.md) and removes direct reflection from the
globe or local view. Emission, section colors and readings stay unchanged.

| Layer | Low | High | Unit |
| --- | ---: | ---: | --- |
| Iron | 29.75 | 30.25 | mass % |
| Temperature | 3000 | 5200 | K |
| Pressure | 0 | 160 × 10⁹ | Pa |
| Density | 3500 | 6500 | kg/m³ |
| Liquid | 0 | 100 | mass % |
| Mean gravity magnitude | 0 | 10 | m/s² |

See the [motion windows](motion-view.md#measurements-at-a-committed-endpoint) for acceleration and velocity.

## Neighborhoods

[Inspect](../@engine/src/planet-view/fn/Inspect.cpp) can read axis-aligned cubes
in the fixed planetary frame at the same time as the point. Each cube has
bounds XYZ ± half-width, in metres. The center is the original selected
XYZ, including for a one-sided surface pick or a vacuum point. Results
follow requested width order. Nonpositive widths, nonfinite widths and
unrepresentable bounds fail the request. The operation retains no
neighborhood cache and performs no physical work. The frame can reuse
the two inspector cubes when the retained snapshot, center and widths
are the same.

[The S09d volume read](spatial-queries.md#point-and-volume) supplies the
positive intersections in S01 point order and integrates occupied
volume, component masses, internal energy and momentum. Geometric
touching contributes zero volume. On the current planet, each committed
tetrahedron is homogeneous and has its own occupied S04 state. For
intersection volume Vᵢ in tetrahedron i with full volume Wᵢ and mass
Mᵢ, its sampled mass is mᵢ = (Vᵢ/Wᵢ) Mᵢ. The
[thermal volume read](../@simulation/src/spatial-thermal/fn/ReadThermalVolume.hpp)
uses Σ(mᵢ Tᵢ)/Σmᵢ for temperature in K and Σ(Vᵢ Pᵢ)/ΣVᵢ for pressure
in Pa. Its liquid mass for each component is the sum of that component's
S04 liquid mass in each cell times Vᵢ/Wᵢ. The liquid share divides the
sum of those liquid masses by the sampled total mass. For a cube
containing vacuum and matter, occupied mean density divides the sampled
mass by ΣVᵢ. With S04 available, a cube wholly in vacuum has 0 kg of
liquid and no material density, temperature, pressure or liquid mass
percentage. Omitting S04 leaves the cube's thermodynamic measurements
unavailable. Individual committed cells can be on opposite sides of a
phase transition. The thermal query integrates their
independent S04 solutions with the original [applicability limits](mixture.md).
Momentum gradients are allowed. The view rejects gradients of component
density and internal energy density. Integrating a transition within
an affine thermal field requires a separate law and verification.

The S05 vector and potential are evaluated at XYZ. The separately
labelled S05 mean belongs to the entire tetrahedron containing the
point. No cube average of acceleration is evaluated.

## Reproducing a comparison

Start seed 42, refinement 1, 14 415 511 680 000 000 steps and target zero. Read the site
(−2496000, 1872000, 2340000) m through [planet control](planet-control.md).
Keep the fixed site while moving between globe, cut and Inspector. Compare
the point and the two centered cubes with half-widths 100 000 and
500 000 m at steps 0 and 5. Repeat at a resolved interface and at a
vacuum position. The [engine test binary](../@engine/test/planet-view/QueryPlanet.cpp)
accepts `--planet-query 42 1 14415511680000000 0 -2496000 1872000 2340000`. Use a trailing
`0` for the no-mixing comparison. The reference scans the committed
tetrahedra with a separate clipper and sums their sampled inventories
and S04 properties directly. It shares the production initial
conditions and material laws. Compare the seed, actual and initial
counts, revision and clock along with the physical measurements. The
[seeded display comparison](seeded-display.md) records the historical
S08 geometry and its site values.

The [layer control](../@engine/test/planet-view/NeighborhoodChecks.cpp)
puts the cube center in a gap. A tangent cube measures zero volume.
The wider cube intersects 0.125 m³ of 4 000 kg/m³ solid and 0.25 m³ of
8 000 kg/m³ liquid. It yields 2 500 kg, 4 600 K, 23⅓ GPa and 80 mass %
liquid from the prescribed cell states. The checks repeat the same
geometry after reversing the point order and after rebuilding the
index. Reversing the stored inventory requires rebuilding its
material and gravity bindings.
