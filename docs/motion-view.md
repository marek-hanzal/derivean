# Reading a moving material volume

The [cut and inspector](planet-view.md) keep a fixed position and a separate
material observation. A surface can leave that position. The material can still
be followed while its original volume remains identifiable.

## Measurements at a committed endpoint

[Source](../@engine/src/planet-view/schema/Source.hpp) borrows the S01 matter,
bound S04 column, S05 mechanics, reference, run identity and optional S10
report from one retained [snapshot](../@engine/src/planet-run/schema/Snapshot.hpp).
A substituted report fails the snapshot binding check even at equal column
length. [Validation](../@engine/src/planet-view/fn/PointValues.cpp) checks the source
bindings and column lengths. Neither a read nor a projection advances the
model. A rejected candidate cannot update a selection. The initial and
restored reports need only the instantaneous acceleration column. Without
that column the acceleration layers are unavailable. A missing vector never
means equilibrium.

The pressure and gravity vectors are the endpoint contributions applied by
S10 to the same material volume, expressed in the fixed planet axes. The net
acceleration is their componentwise sum. Opposing vectors can cancel even
when both contributions are large. These are instantaneous accelerations,
so multiplying by a long root interval need not reproduce the momentum change.
The older gravity layer measures the magnitude of the S05 volume mean.
The S05 field at the exact site is a separate measurement available even
in vacuum.

For the physical meaning of momentum density and the pressure and gravity
terms see [Mullen, Hanawa and Gammie (2021), §2.1, p. 3, equations 2, 3 and 6](https://arxiv.org/pdf/2012.01340#page=3)
and the [gravity credit](credits.md#isolated-gravitational-field). Those
equations give the continuum balance for self-gravitating inviscid flow.
They specify neither the discrete force error nor any material fit. This
view uses the committed solution without another force calculation.

| Cut layer | Magnitude shown for each volume | Linear color interval |
| --- | --- | --- |
| `pressureAcceleration` | Pressure contribution | 0–10 m/s² |
| `gravityAcceleration` | Gravitational contribution to motion | 0–10 m/s² |
| `resultantAcceleration` | Vector sum of those two contributions | 0–10 m/s² |
| `speed` | Integrated momentum divided by total mass, then magnitude | 0–1000 m/s |

The acceleration windows use the existing gravity scale. The speed window
covers its upper endpoint sustained for 100 s as a display convention.
Colors clamp at the window ends. The legend and inspector retain signed
XYZ components and magnitudes outside that range. Rotation of the cut
leaves those axes fixed. Display formatting rounds only the printed digits.
Geometry uses the original S01 corners at their actual positions.

[Site velocity](../@engine/src/planet-view/fn/Inspect.cpp) divides local
momentum density by local mass density through the S01 point sample.
An anchored crossing uses the occupied owner's trace at its reported XYZ.
This can differ from the mass-weighted velocity of the whole volume when
momentum varies across it. Each patch in the speed layer represents the
whole owner. A zero mean need not imply rest throughout its interior.
Vacuum has no S10 volume, material velocity or temperature. Gradients
of component density or internal energy density invalidate a single
S04 value over a patch. The [renderer](../@render/src/section/fn/ProjectSection.cpp)
and the engine reject this case while accepting momentum gradients.

## Following material across revisions

An accepted [selection](../@app/src/planet/service/PlanetFrames.cpp) records
the run, revision, fixed site, original owner slot, ordered component masses
in kg, volume centroid in m, volume in m³ and temperature in K. Only this
small record is retained. A desktop click uses the last visible frame for
both the position and the original owner. If a newer sample has committed
in the meantime, the fixed site is already queried on that sample. A prepared
but unsubmitted frame cannot replace the image used for the click. A staged
`game_set_view` pick uses its retained snapshot for both coordinates and owner.
Selecting vacuum records the run and the empty site. Restoration rejects old
picks and observations from either kind of site. Changing a layer or zoom cannot
start tracking a later occupant. A new pick can. The fixed site is queried
afresh on each frame, including when it becomes empty or encounters a
different owner. The
[material read](../@engine/src/planet-view/fn/ObserveMaterial.cpp) independently
follows the original slot, even across a jump that skips presented frames.
The inspector reports current values and, on a later revision, the signed
changes from selection. Centroid displacement is the difference of the
two centroids. It describes the volume as a whole. It does not measure a
particular corner, the exterior boundary, or the path length.

In the [local view](voxel-view.md), opening the inspector changes the
viewport and can require a different set of regions. A pending window
without terrain has no physical reading. Once complete, the
[replacement](../@app/src/planet/service/LocalTerrainAppearance.cpp)
keeps the original hit and measurement only if the identical committed
snapshot still exposes that voxel face in the loaded geometry. A different
revision or run clears both. The [desktop check](../@app/test/ui/LocalTerrainDesktopTests.cpp)
opens and closes the inspector at a picked face on seed 0, 200 initial
volumes, 20 s.

S10 preserves owner order during motion.
[S09e](../@world/src/refined-inventory/fn/BuildRefinedInventory.cpp) replaces
only a split parent's slot with its first child and appends the remaining
children. The [run checks this order](../@engine/src/planet-run/fn/RefinedPlanetLayers.cpp).
With uniform positive mass density a proper subdivision gives the first
child less mass. The complete ordered component ledger must still match
exactly. A mismatch, a missing slot, an older revision or a changed run
invalidates comparison. Another volume with equal mass and composition
cannot substitute for the original. Splitting the selected volume ends
the comparison. Select a child to follow it from that revision onward.
Reordering, merging or exchanging constituents would need an explicit
correspondence before extending this diagnostic. Loading starts a fresh
selection history, even at the same physical time.

## Reproduction and limits

1. Start paused at step 0 with seed 42, refinement 1 (800 initial volumes),
   mixing amplitude 0.01 and N = 14 415 511 680 000 000. The default divides
   4 568 000 000 Julian years into exact 10 s intervals. The form shows
   the total count, duration per step and age at target separately. An
   explicit positive 64-bit N changes the interval. Use the same binary for the
   controls with seed 43 and with zero mixing.
2. With [planet control](planet-control.md), select
   `positionMeters = [-2496000, 1872000, 2340000]`, open the section at
   angle 0 and zoom 1, and show the inspector. Use the opposite XYZ in a
   second run for the same initial depth. Record run, revision, step,
   exact seconds, selected volume, section axes, offset and layer. Compare
   pressure, gravity, their vector sum, mean speed and site velocity.
3. Request one step and wait for a committed paused revision. Keep the
   original selection. Changing the layer alone preserves the material
   observation. Compare the signed centroid shift and changes in volume
   and temperature against the same owner's S01 corners and S04 column.
   Repeat through step 5 (50 s), then compare a single five-step jump
   from the original setup. Check vacuum and a surface crossing separately.
   Read the submitted revision before interpreting any screenshot.
4. Save, load and select again. Compare the instantaneous vector columns
   and the next step. A surface displacement requires an independent
   crossing measurement along the same ray on both revisions.

The [historical 100 s control](motion-state.md) at `588e5bbf` used seed 42,
200 initial volumes and N = 1 441 551 168 000 000. In a separate direct
integration a [trial at 110.842439 s](motion-run.md#rejected-material-trials)
had no joint S04 solution in the supported pressure domain through 170 GPa.
That time belongs to a trial. It does not measure a pressure or date a
physical transition. On rejection the UI must retain the last committed
sample at 100 s. Shorter steps cannot extend the pressure range or remove
an initial force imbalance. Compare the same initialization, resolution
and elapsed time when investigating sensitivity to step size.

The [focused engine fixture](../@engine/test/planet-view/MotionReadings.cpp)
uses prescribed endpoints. Two 10 kg volumes exchange sites while keeping
their slots. A 40 kg/(m³ s) X derivative of X momentum density, uniform
density of 10 kg/m³ and a site 0.25 m below the centroid in X give
2 m/s there and 3 m/s at the centroid. A second owner has exactly
opposing accelerations. The tracked centroid moves by (3, 0, −0.125) m,
volume changes by −0.5 m³ and temperature by +100 K. All these differences
are exactly representable. The [section control](../@app/test/matter/SectionProjectionTests.cpp)
passes a momentum gradient through triangulation and rejects nonuniform
thermal inputs. These controls test observation, separate from validating
the physical law.

The [desktop boundary check](../@app/test/ui/PlanetBoundaryTests.cpp) starts
seed 42 with 200 volumes and the same mixing and step size. Keep revision 1
visible in the default 1440 × 724 point viewport. Advance 10 s and prepare
revision 2 without publishing it. A click at (0.4, 0.2) on the original
globe selects volume 163. At the same XYZ revision 2 measures vacuum.
The volume remains identifiable. At `29f61e19` the surface retreated
0.181929 m along this ray. At (0.58, 0.2) the surface instead advanced
0.128815 m. A separate site 0.0625 m toward the viewer from that original
hit becomes occupied without acquiring a history through a layer edit.

The same control loads a separate terminal v2 archive made from the moving
inventory at 10 s. This controlled initial condition tests the clock and
does not represent a simulated geological history. Both 100 000 s Day Time
requests exceed the 4096 substep budget at point 23 on `29f61e19`. Each
rejection leaves the committed sample intact. The UI can request one second after
presenting the failure. A caller identifying the current run and revision
can also request a new duration. The check uses 1/3 s after the second
failure and requires an exact cumulative 4/3 s.

## Independent spatial controls

The [native-volume checks](../@engine/test/spatial-accuracy/PlanetChecks.cpp)
keep the same site A, X offsets of 0, 0.0625 and 0.125 m, and vacuum point
10 000 000 m along +X. The two fixed probes at X = −2269132.875 and
−2269132.75 m locate the historical interface at `81bbe54f`. They can now
share one owner. To find the current interface, intersect the positive X
ray from A with its owner's four planes and select the native voxel at
the first exit. The two probes on this voxel must actually resolve different
owners. An absent iron constituent contributes zero to the reported mass
fraction.

At formation, both sides of the measured interface have spatially uniform
momentum. Inside one owner the momentum density can later be affine. Its
integral over a filled cube equals the center value times the cube volume
by reflection symmetry. In the [gradient control](../@engine/test/spatial-accuracy/LegacyChecks.cpp)
the Z momentum density at the center is −2 kg/(m² s). A 0.125 m edge gives
−0.00390625 kg m/s even though the entire tetrahedron has zero momentum.
The single-owner shortcut requires complete occupancy. Both at formation
and 50 s the mixed crop uses the two separate clipped centroids below.
The independently integrated momentum is the sum of the two products
of clipped volume and momentum density sampled at that centroid.

At 50 s the [contact control](../@engine/test/spatial-interaction/PlanetChecks.cpp)
locates the interface again. Its comparison sphere is centered halfway
between the probes. The historical sphere center from `9c5ac263` is read
separately. For the two cube sizes, a single planar contact between the
same two owners must span the crop. Compute its area independently from
the three shared vertices in the stored inventory. The
[reference](../@engine/test/planet-run/InterfaceCube.hpp) does
not call the contact clipper.

For a cube of edge length L centered at c and a face through f, let n
be the unnormalized cross product of its two edge vectors. Measure the
coordinates in units of L from the corner minimizing n·x. The cut is
then the plane Σ wᵢuᵢ = t in a unit cube, with wᵢ = L |nᵢ| and
t = n·(f − c) + Σ wᵢ/2. Keep the d nonzero weights. Without the upper
bounds uᵢ ≤ 1 the enclosed fraction for positive t is the simplex
volume tᵈ/(d! ∏ wᵢ). Each subset S of violated upper bounds translates
this simplex by Σᵢ∈S wᵢ. Inclusion and exclusion, followed by differentiation
in physical distance, gives

```
area = L³ |n| Σₛ (−1)^|S| [t − Σᵢ∈S wᵢ]₊^(d−1) / ((d−1)! ∏ wᵢ).
```

Each translated simplex has centroid coordinate 1 for an axis in S or
0 otherwise, plus the remaining intercept divided by d + 1. Inactive
axes retain the cube midpoint. Use the same signed simplex volumes to sum
the first moments about the center. The other side has opposite first
moments and the remaining volume. Before applying the existing relative
volume and momentum tolerance of 10⁻¹³, round each centroid to a binary64
XYZ for the point query. The controls compare filled cubes with one plane
through their interior, away from edges of the shared triangular face.

Use positive arguments and exact rational arithmetic through the squared
area. Rounding this to binary64 before taking the square root can change
the result by one adjacent value. Allow one relative machine epsilon.
The private split of the neighbor must preserve the measured area exactly.

## Historical S07 observations at `45c33794`

An earlier macOS arm64 CPU check with one worker used seed 42, mixing 0.01,
800 starting volumes and five 10 s steps. At A, owner 403
retained 29.983429409869082 mass % Fe from 0 to 50 s. Its volume changed
from 1.8489604334997737 × 10¹⁸ to 1.8488944191411517 × 10¹⁸ m³ and its
temperature from 4077.4467575812105 to 4077.6523956828669 K. The run kept
800 volumes. The native voxel containing the first +X crossing started
at X = −2264981.875 m at formation. At 50 s the historical sphere center
intersected one owner. Centering at X = −2265002.5625 m instead, with
unchanged Y and Z, resolved owners 403 and 402. Contact areas at cube
half-widths 0.0625 and 0.5 m were 0.016974850683796294 and
1.0863904437629628 m², unchanged after the private subdivision. The
focused run including view, volume and repeated contact checks took
102.34 s wall time, 53.82 s user CPU and 12 517 376 bytes peak resident
memory with Clang at `-O1`. These measurements belong to this initialization
and build. They are separate from physical acceptance criteria.

## Desktop silhouette

For the [desktop check](../@app/test/ui/LocalTerrainDesktopTests.cpp)
use seed 0, mixing 0.01 and 200 volumes at 20 s. Pick (0.645, 0.379) on
the cut, return to the surface, open the 2160 × 998 px local view and
lower the elevation to zero. Sample six headings 30 degrees apart with
a fixed focus, 2 m span and 0.125 m voxels. On `b524d013` the first four
headings filled the test strip. At 120 degrees pixel (1331, 252) had a
covered center and an empty top-left corner. The desktop click must hit
that exact voxel, face and position. Both continuous corner picks must miss.
