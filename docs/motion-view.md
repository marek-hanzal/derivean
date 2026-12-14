# Reading a moving material volume

The [cut and inspector](planet-view.md) keep a fixed position and a separate
material observation. A surface can leave that position. The material can still
be followed while its original volume remains identifiable.

## Measurements at a committed endpoint

[Source](../@engine/src/planet-view/schema/Source.hpp) borrows the S01 matter,
bound S04 column, S05 mechanics, reference, run identity and optional S10
report from one retained [snapshot](../@engine/src/planet-run/schema/Snapshot.hpp).
[Validation](../@engine/src/planet-view/fn/PointValues.cpp) checks the source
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
small record is retained. The fixed site is queried afresh on each frame,
including when it becomes empty or encounters a different owner. The
[material read](../@engine/src/planet-view/fn/ObserveMaterial.cpp) independently
follows the original slot, even across a jump that skips presented frames.
The inspector reports current values and, on a later revision, the signed
changes from selection. Centroid displacement is the difference of the
two centroids. It describes the volume as a whole. It does not measure a
particular corner, the exterior boundary, or the path length.

This correspondence depends on S10 preserving owner order during motion.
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

For the longer control, keep N = 1 441 551 168 000 000 (100 s per step).
On the 200-volume run the integration team observed a pressure above the
170 GPa applicability limit at about 110.842 s, inside the second interval.
The UI must report rejection and retain the last committed sample at 100 s.
A shorter default makes early changes observable. It cannot remove the
initial force imbalance or extend the pressure range. Compare the same
resolution and elapsed time before drawing conclusions about step size.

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
the physical law. The [desktop clock check](../@app/test/ui/PlanetSetupTests.cpp)
uses the isolated final-boundary control to exercise S03 and Day Time
labels without evolving a geologic history.
