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
3.09884472312 × 10²⁰, −8047.12) N, with the last component a numerical residual.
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

## Rejection and cost

[Rollback checks](../@engine/test/gravity-graph/GravityRejection.cpp) cover a
throwing operation, a non-finite position, an unrepresentable acceleration
at 10²⁰⁰ m and a late change of one metre to the last projected corner.
Replacing a paused session with rotated fields at the same clock and
revision supersedes the pending work. A valid retry after rejection starts
from the same retained publication.

For the refinement failure take two tetrahedra of height 0.002 m with
parallel right-triangular faces at Z = ±0.0001 m. Their projected face
vertices after the turn are (1, 0), (2, 0), (1, 1) m. Each apex extends
outward from the first vertex. Initialize the upper one a quarter turn
back about Z. Keep the iron density and specific internal energy when
setting up these small points. The initial interaction succeeds. After the
turn the probe still resolves but pair 0, 1 exhausts the refinement budget.
The mechanics decision rejects the whole sample in both time modes.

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

On Apple M3 Max, macOS arm64 release, run the engine test binary five times
under `/usr/bin/time -lp`. With 40 points, the one-thread median assembly
on the initial fields took 0.272 µs and the rebuild after motion took 0.256 µs.
A retained-field probe took 4.546 µs. Each run takes the median of five
batches of 128 assemblies or 32 probes after warm-up. These costs exclude
S01 construction and mechanical integration. The two-thread Day Time
cycle including both thermal reads, integration and S03 publication took
99.019 ms median (98.412–100.831 ms). Peak RSS across the five full
engine test processes was 8,617,984 bytes. These
measurements cover a small control and give no planetary throughput estimate.
