# Resolution at a seeded composition interface

At Deep Time step zero the committed material and clock come directly from
[S08](seeded-graph.md). S08 supplies one homogeneous composition, mass density,
internal energy density and momentum density per tetrahedron. Shell labels
name the original radial groups. The mixed iron fraction and internal energy
may vary between owners of the same shell. A shell label supplies neither
an equilibrium guess nor an additional source of matter.

## Measuring and partitioning the two supports

The [production request](../@engine/src/planet-run/fn/CompositionRefinement.cpp)
uses the two iron mass-fraction traces `mᵢᵣₒₙ / mₜₒₜₐₗ` across each shared
triangular face in the original conforming grid. It compares owners of the
same shell so the measure resolves lateral S08 variation without ranking
prescribed radial interfaces. The cutoff is 64 binary64 epsilons in mass
fraction. Each trace uses rounded allocation, summation and division, and
the difference of the two ratios stays on the unit scale. The cutoff is a
rounding allowance. Zero mixing amplitude leaves lateral differences below it.

Choose the strongest represented jump and keep the first shared face in
committed owner and corner order on a tie. The precision target at that
interface is an individual owner volume at most 75% of the original
one-sided support. Ask for both incident supports to meet it. Refining only
one side would retain the full original response volume on the opposite
trace. The target requires a substantial reduction and leaves room for
binary64 geometry. S09e uses a longest eligible edge midpoint or a proved
interior subdivision. The actual children must meet the volume target.

Each incident tetrahedron has a small interior box that addresses it through
the S09e owner search. The declared read footprint covers the whole inventory
used to rank interfaces. The executive admits a complete pair when the fixed
point limit can hold up to three additional owners per parent. It retains
that limit for every interval. A split consumes at least two slots and leaves
insufficient room to reserve another two parents at their worst-case size.
This bounds storage and work over the life of the resting production planet.
The calculation uses the same criteria at every boundary. Observation
never runs it. No generator, clock target or seed re-enters it.

The [exact conservative remap](material-refinement.md) proves the same occupied
support and checks constituent mass, internal energy, linear and angular
momentum, resolved kinetic energy and the gravitational source before accepting
the candidate. The integration of a constant density is its value times the
occupied volume. Its integral adds over an exact partition, as in equations
3.2 and 3.3 of [Powell and Abel](credits.md#geometry-and-numerical-methods).
The two independently resolved material traces survive. The split creates
smaller independently addressable domains and gives the S05 source-average
acceleration a finer approximation space. There is no inferred subvolume
composition, newly resolved moving material or change to the planetary shape.

## Derived values and physical limits

Check the inherited shell of each child against its unique parent in the
previous immutable matter. Recover S04 from the child's own component masses,
volume and internal energy. For a homogeneous source, rescaling all extensive
inputs by the same positive factor preserves the intensive equilibrium,
including phase fractions, within the inversion and storage tolerances.
Across an interface, use the masses of phases evaluated separately in the
two occupied supports. Weight pressure by occupied volume and temperature by
occupied mass. Add each constituent's phase masses across the occupied pieces. See
[mixture recovery](mixture.md#recovering-pressure-and-temperature).

S05 uses uniform tetrahedral sources. The Newtonian point field is additive
across a partition of unchanged density. The per-owner mean acceleration
`ḡᵢ = ∫ g dm / mᵢ` represents a different quantity. For exact averages on a
parent and its children, the reduction in the integrated squared error of
representing `g` by one mean per support is

```text
Σᵢ mᵢ |ḡᵢ − ḡparent|²
```

This follows by expanding the square on each child and integrating the
zero-mean residual. The native check samples the unchanged analytic point
field at child centroids and compares both representations at the same
positions. That sample measures local improvement in the reported mean-load
approximation. It does not bound the continuous approximation error or imply
an improvement in S05's analytic point kernel. The approximate S05 total
binding energy must remain within twice the existing 10⁻⁴ interaction
criterion plus the S09e source allowance of 10⁻¹⁰ and binary64 reduction
rounding of 1024 epsilons. This is a numerical consistency check on two
integrations. S09e's exact partition and source-density bound carry the
physical energy argument. No force or torque changes momentum at this step.

The [production graph](../@engine/src/planet-run/fn/PlanetGraph.hpp) declares
the accepted S09e settlement, original matter view and cancellation token as
inputs to both S04 and S05. S04 also reads the original layer map, which it
shares with the subdivision request. S05 reads the original binding energy.
The attempt owns the original view and the immutable map for the lifetime of
the calculation, including a pause or a retry against private matter. S04 and
S05 call their calculations directly. Their validation decisions reach S03
before the interval can publish. An unchanged view takes
the cache path, sharing S04 values and reusing verified S05 results at the new
revision. Publication replaces the matter, index, shell map, material, gravity
and surface reference together. A failed refinement or integration retains the
previous boundary. The reader must keep the new sample handle even if an old
selection's point number still exists. [Run ownership](planet-run.md) ·
[Gravity source averages](gravity.md#mechanical-results)

## Restoration

The archive stores the committed tetrahedron order, coefficients, layer
labels and exact clock, plus the locked initial configuration. Rebuild S04
and S05 from those inputs. The immutable initial count comes from the
original surface refinement and is independent of actual count. The current
partition already accounts for the consumed point capacity. Contacts and
query indices follow from the stored geometry. The production graph uses
an empty continuation. [Planet archive](planet-archive.md)

The native v2 check at the measured revision saved the same 800-owner,
seed-42 run at k=0 and k=1. The files occupied 131,315 and 131,649 bytes.
After decoding with one worker in place of four, the restored snapshot and
its next committed physics encoded to exactly the same bytes as the live
control with the run identity fixed. The next index and S05 binding energy
also agreed. A separate generic archive control round-tripped an affine
energy density derivative of (15, −12, 1) J/m⁴. The production graph requires
the uniform source contract for S04 and S05.

## Native measurements

Release CPU measurements at `5f7054c6` on macOS arm64, Apple M3 Max, with four
queue participants, 16 Deep Time intervals and the S07 default scenario.
Initialize at k=0, apply the first physical interval, then advance to k=5.
The engine's existing `--planet-history` check compares the actual owner
geometry against the independent S08 reference at k=0 and runs the same
physics across distinct command paths and worker counts.

| Seed | Amplitude | Owners k=0 → k=1 → k=5 | k=0 initialization (s) | First interval (s) | Peak resident process bytes |
| ---: | ---: | :--- | ---: | ---: | ---: |
| 42 | 0.01 | 200 → 202 → 202 | 0.800 | 0.723 | 5,898,240 |
| 42 | 0.01 | 800 → 802 → 802 | 3.215 | 3.040 | 11,288,576 |
| 43 | 0.01 | 800 → 802 → 802 | 3.263 | 3.109 | 11,091,968 |
| 43 | 0 | 800 → 800 → 800 | 3.221 | 0.00047 | 8,224,768 |
| 42 | 0.01 | 3,200 → 3,202 → 3,202 | 21.824 | 30.950 | 29,048,832 |

Each row is a separate process and physical initial condition. Times are
single observations under varying load. The first interval on an active
interface includes re-integrating S05 for the entire inventory. The later
intervals in these runs cost 0.019–1.484 ms each, including publication.

Seed 42 at 800 owners selected the face between owners 418 and 427.
The iron mass fractions differ by 0.00082716533. The largest child on
each side retains half the original volume, from 1.57876 × 10¹⁸ and
1.85594 × 10¹⁸ m³ to 7.89380 × 10¹⁷ and 9.27971 × 10¹⁷ m³. At the
four child centroids the physical point acceleration before and after the
partition agrees within 10⁻⁸ m/s². The sample RMS errors of the mean
load fall from 0.508234 to 0.009504 m/s² and from 0.568118 to
0.011147 m/s², respectively. Total binding energy differs by
6.14122 × 10²¹ J on a magnitude of 1.67904 × 10³² J. The corresponding
relative numerical change is 3.66 × 10⁻¹¹.
