# Gravity in a calculation pass

## One source per pass

The [graph bindings](../@simulation/src/gravity-graph/fn/GravityGraph.hpp) use the
[finite-volume field](gravity.md) for all reads. A retained [material
inventory](matter.md#committed-inventory) is sufficient before the first tick.
Call `assemble` with its fields and `sample` with those same fields, the
returned field and a position in metres. An unavailable reading has an empty
optional and a rejection reason. An explicit empty inventory yields a present
reading with zero potential and acceleration. A spatial reindex preserves the
field identity. Reloading different fields at the same revision does not.

1. Put all coupled sources and readers in one [S03 group](architecture.md#coupled-areas-and-feedback).
   The owner of a change produces `Sources`, the complete immutable S01
   inventory for this pass. Include distant material even when it has no
   active process or visible geometry. Keep point and component order stable.
2. `AssemblyNode` binds `WorkingField` to that exact object. `ProbeNode` and
   `MechanicsNode` each require both ports and can run together. Include the
   nodes needed for the calculation. A point query alone needs no mechanical
   integration. Both reject a mixture of source identities.
3. Publish ports across subgraphs only where a dependent calculation needs
   them. This grants access inside the pass. On an assembly, query or
   integration failure the decision rejects the interval with the solver's
   reason before the dependent node can read a result. S03 also rejects a
   thrown calculation. A repeat starts again from the unchanged inventory.
4. Only the owner of the change projects the accepted geometry. In joint
   validation, check the combined candidate with `validateProjection`
   against the field from this pass. The check compares all four corners,
   component keys and masses, momentum and internal energy of each point.
   A later projection cannot silently change what a consumer already read.
5. [S03 commits](architecture.md#requests-and-publication) the S01 successor
   and clock together. Derive public reads from that new immutable object.
   Trial fields stay in the executor's result slots and expire on completion
   or rejection. Neither the continuation nor a diagnostic trace owns one.
   A retained earlier reading stays valid for its own snapshot.

## Prescribed displacement

Run `mise run test-engine`. The [test-only cycle](../@engine/test/gravity-graph/GravityCycle.hpp)
returns both committed frames to the section target. Each frame has the
`MatterView`, gravity field, probe reading and [thermal readings](thermodynamic-graph.md)
for the identical material fields. No player, seed, camera or time step enters
the gravitational law.

The [iron inventory](../@simulation/test/gravity-spheres/GravitySpheres.hpp)
uses 1 GPa and 2100 K. Each equal-volume icosahedron has 20 tetrahedra, mass
3.62304276755 × 10²¹ kg and equivalent radius a/2 with a = 1,000,000 m.
The exposed surfaces are prescribed and need no hydrostatic equilibrium.
The initial centers lie at (±a, 0, 0). An external operation sends (x, y, z)
to (−y, x, z) at the end of one interval. In the first control it acts on both
bodies. In the second it acts only on points 20–39. Every corner retains its
distance from the origin. No component, momentum or internal joule changes.

The full Deep Time interval and one Day Time second exercise the same plan.
A notification wakes a dormant receiver on the initially negative sphere.
The receiver reads the result at (a, a, 0) and sums the forces on points
0–19. The test pauses before this read, resumes, compares the private and
committed results exactly, and repeats with one and two threads. A requested
second pass must allocate a fresh field and publish a single successor.
Replays use exact equality for identical numerical inputs within one build.

| Quantity | On X | Both turned | Positive sphere only |
| --- | ---: | ---: | ---: |
| Gravitational energy (J) | −2.53192152116 × 10²⁷ | −2.53192152116 × 10²⁷ | −2.71340694205 × 10²⁷ |
| External change in gravitational energy (J) | 0 | 0 | −1.81485420895 × 10²⁶ |
| Change in material internal energy (J) | 0 | 0 | 0 |

The X and Y probe components in m/s² change from (−0.04325634034,
−0.26319787806) to (−0.26319787806, −0.04325634034) when both bodies turn.
The absolute Z residual stays below 1.2 × 10⁻¹⁷ m/s². Moving only the positive
body gives the unchanged body a force of (3.09884472312 × 10²⁰,
3.09884472312 × 10²⁰, −16239.12) N, with the last component a numerical residual.
Gravitational energy includes [analytic self energy](gravity-interaction.md#self-energy-of-a-uniform-tetrahedron),
using [the separate energy
convention](credits.md#isolated-gravitational-field). The control supplies
no equation of motion or mechanism to convert that change into heat.

## Independent comparisons

For the [ideal disjoint spheres](credits.md#gravity-across-a-prescribed-displacement)
use the stored mass m of each body. Define A = Gm/a², P = Gm/a, F = mA and
E = mP with the [same central value of G](credits.md#physical-constants-and-blackbody-color).
The two distances from the probe are a and √5 a. Summing the two center
contributions gives Φ/P = −1 − 1/√5 and **g**/A = −(2b, 1 + b, 0) with
b = 1/(5√5). Turning both exchanges X and Y. The force on the first body
starts at (1/4, 0, 0) F. Moving only the second changes the separation from
2a to √2 a and the force to (1, 1, 0) F/√8. Integrating the attractive
inverse-square force from infinity gives −Gm²/d at separation d. Each
body retains its self energy. The expected difference is (1/2 − 1/√2) E.

To isolate shape error, independently integrate just the exterior probe and
the cross-body interactions of the two polyhedra in units a = m = G = 1.
For each face with vertices relative to its center, combine the vertices with
coefficients u, (1−u)v and (1−u)(1−v)w. The fourth vertex is the center.
The triangular Jacobian gives normalized mass weight 6(1−u)²(1−v)/20 on
the unit cube. Apply a [Gauss–Legendre rule](credits.md#gravity-across-a-prescribed-displacement)
of order n in each coordinate. Sum −1/r and the source displacement divided
by r³ with those weights. Use all pairs of nodes from different bodies for
the force and mutual energy. The two solids are separated, so no singular
pair or self-energy approximation enters this comparison.

| Absolute discrepancy from ideal spheres | n = 4 | n = 6 | n = 8 | Test allowance |
| --- | ---: | ---: | ---: | ---: |
| Larger probe component / A | 0.00100891 | 0.001005970 | 0.001005963 | 0.0011 |
| Potential / P | 0.000144614 | 0.000144378 | 0.000144377 | 0.00016 |
| Initial force / F | 0.0000077173 | 0.0000077170 | 0.0000077170 | 0.00002 |
| Diagonal force X / F | 0.000156420 | 0.000156546 | 0.000156546 | 0.0002 |
| Mutual energy change / E | 0.0000452033 | 0.0000452105 | 0.0000452105 | 0.00006 |

These absolute allowances round the observed shape differences upward with
room for integration error. They apply to this resolution. The much tighter
symmetry tests use 10⁻¹⁰ of A and P for the point query and 10⁻⁹ of E or of
each individual self-energy magnitude for a rigid turn. A signed coordinate
permutation preserves the geometry and quadrature choices. These regression
limits allow floating-point evaluation differences and separately catch
orientation-dependent quadrature. They are numerical checks, with no claim
of laboratory calibration.

## Two controls at a 0.2 mm gap

The [close-pair test](../@engine/test/gravity-graph/GravityClosePair.cpp)
keeps the iron density and specific internal energy. Start the upper body
a quarter turn back from each specified configuration. The lower body stays
fixed. Both controls use the probe at (1,000,000, 1,000,000, 0) m.

Run the same graph with one and two workers in each clock. Pause before
the remote read and repeat the private calculation once. The receiver on
the lower body must obtain the new force and probe reading. Compare both
passes with the single published successor and with the specified geometry
at revision 2. The retained revision 1 probe must still agree exactly.

Use the [interaction threshold](gravity.md#adaptive-interaction-error) of
10⁻⁴ relative to the reference mutual energy magnitude and force vector
length. For every nonzero force component also require 10⁻⁴ relative to
its own magnitude. This additional regression check keeps small lateral
forces visible when the vertical component dominates. For a zero component
use 10⁻⁴ of the vector length. The reaction must be exactly opposite.

### Parallel faces

Two tetrahedra of height 0.002 m and mass 2.306500661954582 kg each
have parallel faces at Z = ±0.0001 m. After the turn both faces project
to (1, 0), (2, 0), (1, 1) m. Each apex extends outward from the first
vertex. Bringing the faces together increases binding.

| Quantity | Before | After |
| --- | ---: | ---: |
| Lower body force Z (N) | 8.51411311 × 10⁻¹⁴ | 6.53434574 × 10⁻⁹ |
| Mutual energy (J) | −1.99321465 × 10⁻¹⁰ | −1.73755611 × 10⁻⁹ |
| Total gravitational energy (J) | −1.94342750 × 10⁻⁹ | −3.48166215 × 10⁻⁹ |
| Potential at (a, a, 0) (J/kg) | −2.17707986 × 10⁻¹⁶ | −2.17708122 × 10⁻¹⁶ |

#### Independent separation integral

Check the [thin-volume interaction](gravity-contact.md) by integrating
the distribution of separations directly. Use the horizontal leg L = 1 m
as length unit. For projected displacement (x,y) from lower to upper, put
A = 1 − max(−x,0) − max(−y,0) and B = 1 − max(x,0) − max(y,0). Let t and p−t
be the depths into the two volumes in units of their height. The projected
overlap is a right triangle of leg max(0,min(A−t,B−p+t)). Its area and the
two normalized densities of 6 give the weight

`18 ∫₀ᵖ max(0,min(A−t,B−p+t))² dt`.

Integrate this piecewise quadratic exactly by splitting at the intersection
of the lines and their zeros. For p in [0,A+B] use z = 0.0002 + 0.002p and
R² = x²+y²+z². Multiply the weight by [−1/R for energy and z/R³ for the
vertical force](gravity-interaction.md#resultants-for-mechanics). Reflection
in the gap midplane exchanges the bodies and cancels both horizontal forces.

For r and v in [0,1] take (x,y) = (rv,r(1−v)) twice and (r,−rv) four times
by symmetry. The Jacobian is r. Use [Gauss–Legendre integration](credits.md#gravity-across-a-prescribed-displacement)
on v, r and p. Split r at powers of two times 0.0001 through 0.4096,
then at 1/2 or 1/(2−v) respectively. Split p at |A−B|, A and B in sorted
order. The weight alone integrates to one within 5 × 10⁻¹³ at order 24.

| Order per panel | Force Z / (Gm²/L²) | Mutual energy / (Gm²/L) |
| ---: | ---: | ---: |
| 8 | 18.40303595629 | −4.89357105805 |
| 12 | 18.40304655162 | −4.89357160597 |
| 16 | 18.40304656027 | −4.89357160637 |
| 24 | 18.40304656027 | −4.89357160637 |

The observed relative differences were 8.30 × 10⁻¹⁰ in mutual energy
and 1.17 × 10⁻⁶ in vertical force.

### Crossing edges

Each body has mass 3.5427850167622386 kg. The final corners in metres are

| Body | Long edge endpoints | Other edge endpoints |
| --- | --- | --- |
| Lower | (±32, 0, 0) | (0, 0.024, 0), (0, 0.024, −0.002) |
| Upper | (0, ±32, 0.0002) | (0.024, 0, 0.0002), (0.024, 0, 0.0022) |

Turning the upper body from parallel to perpendicular reduces binding.
The probe potential still decreases. The receiver on the stationary lower
body reads the following force components at revision 2 in all four runs.

| Quantity | Committed result | Relative error against the rectangle integral |
| --- | ---: | ---: |
| Lower X (N) | 4.79683863961 × 10⁻¹⁴ | 1.2684 × 10⁻⁵ |
| Lower Y (N) | −4.79683863961 × 10⁻¹⁴ | 1.2684 × 10⁻⁵ |
| Lower Z (N) | 1.15323635246 × 10⁻¹¹ | 8.3783 × 10⁻⁸ |
| Mutual energy (J) | −1.10073996614 × 10⁻¹⁰ | 1.3705 × 10⁻⁸ |

The Euclidean force error divided by the reference magnitude is
1.1219 × 10⁻⁷. The X and Y magnitudes are each just 0.416% of the Z
magnitude. An absolute allowance of 10⁻⁴ of Z would permit a 2.4% error
in either lateral component. The component checks limit this to 0.01%.
Total gravitational energy changes from −7.56712596574 × 10⁻¹⁰ J to
−5.33686966278 × 10⁻¹⁰ J.

#### Independent rectangle integral

Normalize distances by the half-length L = 32 m. Set w = 0.024/L,
h = 0.002/L and g = 0.0002/L using lengths in metres. For half-length
fractions a,b in [0,1] put A = 1−a and B = 1−b. Axial positions u and v
range over [−a,a] and [−b,b]. At fractional depths p,q in [0,1] the
separation from lower to upper fills a rectangle at z = g + h(Ap+Bq).

- x = wB−u ranges from wB−a to wB+a.
- y = v−wA ranges from −b−wA to b−wA.

The volume Jacobians give joint mass fraction 9AB du dv da db dp dq.
Integrating the two depths at fixed d = Ap+Bq replaces AB dp dq by
min(d,A,B,A+B−d) dd for 0 ≤ d ≤ A+B. This is the overlap length of
[0,A] and [d−B,d]. The resulting reference needs only a,b,d as variables.

At each corner put R = √(x²+y²+z²), X = asinh(y/√(x²+z²)),
Y = asinh(x/√(y²+z²)) and Ω = atan2(xy,zR). Take the alternating corner
sum (upper right and lower left positive) of (−X,−Y,Ω) for the force and
of zΩ−xX−yY for the mutual energy. Differentiating once in x and once in
y recovers [the Newtonian integrands](gravity-interaction.md#resultants-for-mechanics)
(x,y,z)/R³ and −1/R. Positive z fixes the sign of the
[solid angle](credits.md#crossing-slender-volumes). Multiply by 9 and
the depth weight, then restore units with Gm²/L² and Gm²/L respectively.

Split b at w/(1+w) and w. Split a at b, w(1−b) and 1−b/w whenever
interior. These cuts follow both moving rectangle boundaries and the
change in the smaller depth. From both ends of each a or b interval,
place panels at distances g, 3g, 9g and so on up to its midpoint.
Split d at A and B. Use [Gauss–Legendre nodes](credits.md#gravity-across-a-prescribed-displacement)
per panel. Orders below are for each of a,b and for d respectively.

| Orders | Lower X (N) | Lower Y (N) | Lower Z (N) | Mutual energy (J) |
| --- | ---: | ---: | ---: | ---: |
| 6 × 10 | 4.79689920505 × 10⁻¹⁴ | −4.79689900707 × 10⁻¹⁴ | 1.15323644920 × 10⁻¹¹ | −1.10073995155 × 10⁻¹⁰ |
| 8 × 14 | 4.79689948196 × 10⁻¹⁴ | −4.79689948096 × 10⁻¹⁴ | 1.15323644908 × 10⁻¹¹ | −1.10073995106 × 10⁻¹⁰ |
| 12 × 18 | 4.79689948323 × 10⁻¹⁴ | −4.79689948323 × 10⁻¹⁴ | 1.15323644908 × 10⁻¹¹ | −1.10073995106 × 10⁻¹⁰ |

The 12 × 18 values also hold to the displayed precision with panel
growth factors 2 and 4 at orders 12 × 20 and 14 × 22 respectively.
The largest relative change from 8 × 14 to 12 × 18 is below 5 × 10⁻¹⁰.
A separate integration retaining p,q instead of d gives the same X and Z
at orders 14 × 8. For that check omit the cut at a = b, use panel growth
factor 4 on a,b and bisect both unit depth intervals. The lateral components
have opposite signs by exchange symmetry.

## Rejection and cost

[Rollback checks](../@engine/test/gravity-graph/GravityRejection.cpp) cover a
throwing operation, a non-finite position, an unrepresentable acceleration
at 10²⁰⁰ m and a late change of one metre to the last projected corner.
Replacing a paused session with rotated fields at the same clock and
revision supersedes the pending work. A valid retry after rejection starts
from the same retained publication.

### Overflow of the total energy

The numerical range control uses two right tetrahedra with legs L = 2.29 ×
10⁶² m and equal masses m = 1.3849370539 × 10¹⁹⁰ kg. Keep the same density
and specific internal energy as in the sphere control. This extreme size
only exercises arithmetic. The Newtonian model has no physical validity
at this compactness. In units of L, both horizontal base triangles have
vertices (16, 0), (17, 0), (16, 1) after the move. They lie at Z = ±1
with apices at (16, 0, ±2). Start the upper body a quarter turn back.
The [mutual binding energy](gravity-interaction.md#resultants-for-mechanics)
in units of Gm²/L has magnitude below 1/20 initially and at least 1/√18
after the move, using the minimum and maximum possible distances.

Bound each self energy independently of the vertex potentials. For two
uniform points in a unit right tetrahedron the density of their displacement
is [6(1−t)³](gravity-interaction.md#independent-checks), where t is the
larger of the sums of positive and absolute negative coordinates. In each
octant write the displacement as t times a direction. The radial integral
including [the factor ½](credits.md#isolated-gravitational-field) is
3∫₀¹ t(1−t)³ dt = 3/20. Multiply this by the integral over the unit square
of the following weights divided by the corresponding direction lengths.

| Absolute direction coordinates | Weight including multiplicity |
| --- | ---: |
| (u, (1−u)v, (1−u)(1−v)) | 2(1−u) |
| (u, 1−u, v) | 6 |
| (uv, (1−u)v, 1) | 6v |

The first row covers equal signs. In the six mixed cases the like-signed
pair sums either to t or to tv. Bound each factor by its endpoints in
each square cell, dividing the smallest weight by the largest length for
the lower sum and conversely for the upper sum. At 128² and 256² cells
the respective bounds on the magnitude are [1.53458, 1.56280] and
[1.54157, 1.55569]. Use the wider [1.53, 1.57] in the test. The binary64
maximum is 3.216 in the same units, between 2 × 1.57 + 1/20 and
2 × 1.53 + 1/√18. Both probes still resolve. S03 must reject the total
energy after the turn and preserve the initial −1.75560168 × 10³⁰⁸ J.

### Cost

On Apple M3 Max, macOS arm64 release, run two batches of five engine tests
under `/usr/bin/time -lp`. With 40 points and one thread, each process takes
the median of five batches of 128 assemblies or 32 probes after warm-up.
These costs exclude S01 construction and mechanical integration. The
two-thread Day Time cycle includes both thermal reads, integration and
S03 publication. Report the batch medians and the highest whole-process
RSS in each batch.

| Batch | Assembly (µs) | Rebuild (µs) | Probe (µs) | Cycle (ms) | Cycle range (ms) | Peak RSS (bytes) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| First | 0.288 | 0.290 | 4.934 | 269.426 | 104.726–335.038 | 8,519,680 |
| Repeat | 0.282 | 0.284 | 4.837 | 103.798 | 101.365–104.296 | 8,470,528 |

Machine load was uncontrolled. The variation between consecutive batches
limits timing comparisons. This small control gives no planetary throughput estimate.
