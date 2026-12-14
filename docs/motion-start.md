# The first moving state

## Construction and independent checks

Use the [S07 inventory](initial-planet.md) at physical time zero.
The [static graph](initial-graph.md) keeps three calculations separate.

1. The S06 midpoint solution and its radial doublings check pressure
   coverage. They can reject an input. They supply no occupied values.
2. The [S07 spherical calculation](initial-equilibrium.md) prescribes mass
   by component and point at the common specific entropy. Its four-shell
   reference has R = 6,307,097.577 m and central pressure 157.861746 GPa
   for the default parameters. The reference temperature and pressure in
   each shell describe the half-mass reading. [Check the returned profile](../@simulation/src/initial-planet/fn/VerifyCoverage.cpp)
   at its own center, inner faces and half-mass pressures on the specified
   isentrope. Mixing an S07 pressure into the S06 convergence sequence
   would change discretization during a refinement.
3. On the requested angular grid the 3D solve can move shared vertices,
   retaining each point's original Fe and Mg₂SiO₄ kilograms. The resulting
   volume determines the pressure and energy on the isentrope. Recompute
   the actual volume, total internal energy U and gravitational energy W
   from the final tetrahedra. The first state has zero momentum at every
   point with no gradients, hence zero kinetic energy, linear momentum
   and angular momentum. No physical interval elapses between the radial
   prescription and this initial state. No reference pressure, acceleration
   or energy correction persists into motion.

For the [local comparison](../@simulation/src/initial-planet/fn/VerifyEquilibrium.cpp)
assemble S01, then recover S04 at each point using only its volume,
kilograms and internal joules. Match ordered corners, component kilograms,
density, occupied volume and internal joules exactly to the corresponding
S01 or solver values. Check specific entropy to 10⁻⁹ J/(kg K) and compare
each mass fraction within eight binary64 epsilons relative. This covers
the common projected share, products, sum and division for normal inputs.
Compare with a forward solve at each point's own prescribed pressure and
the input entropy. Use the [S04 recovery budgets](hydrostatic-graph.md)
of 0.05 Pa, 10⁻⁶ K and 10⁻¹⁰ for solid and liquid masses and volumes
relative to that component's total. At the [three-phase intersection](mixture.md#two-solids-and-a-melt)
the volume also fixes the split at given pressure and entropy. Require
the [entropy section](../@simulation/src/isentropic/fn/EntropySection.cpp)
to reproduce that volume within the S04 allowance of 32 binary64 epsilons.
A nearest endpoint outside this allowance cannot supply the check.

Compare occupied volume and internal energy by layer to `Solution.occupied`
and mass to the prescribed shell mass. Sum each constituent independently
over the body. The [2⁻⁴⁰ relative tolerance](hydrostatic-geometry.md#inventory-and-numerical-limits)
uses absolute contributions for signed energy. A retained spherical
radius or shell energy cannot replace the occupied totals.

## What the force limit tests

[Mullen, Hanawa and Gammie (2021), §2.1, equations 3–6](https://arxiv.org/pdf/2012.01340#page=3)
give the pressure and gravitational force densities. For a uniform
tetrahedron with linear nodal acceleration **a** the barycentric weights
each integrate to V/4. The integral of ρ**a** is therefore m times the
arithmetic mean of the four corner vectors. The [S10 force solve](../@simulation/src/planet-motion-force/fn/MotionForces.cpp)
uses the same consistent mass for the pressure and gravity loads, following
[Dobrev, Kolev and Rieben (2012), equations 3.6–3.9](https://doi.org/10.1137/120864672).
This discretization gives two complementary checks.

- Each point stores `pressureForcesNewtons` and `gravityForcesNewtons` as
  the two projected integrals above. Test |**P** + **G**| / |**G**| per
  point. The raw gravity force in `mechanics.volumes` belongs to the
  [mutual quadrature](motion-gravity.md). Pairing it with projected
  pressure would give a different residual. Mechanics retains W, including
  each self contribution and each mutual pair once.
- [Check each moving corner](../@simulation/src/initial-planet/fn/VerifyCorners.cpp)
  before any vector average. Test |**a**| / |**g**| with the total and
  gravitational accelerations from the same mass solve. Both have units
  m/s². Opposing corners can cancel in the point mean. Only the common
  center, corner zero of the central tetrahedra, uses GM/R² from the
  measured total mass and occupied equivalent radius. Its spherical gravity
  vanishes by symmetry, so division by a roundoff residual there has no
  physical scale. This is the [S06 acceleration scale](hydrostatic-balance.md#local-force-test).
  Reject zero gravity elsewhere or nonfinite values anywhere. Report both
  the worst relative corner and the maximum absolute acceleration.

Both maxima must satisfy the caller's **same inclusive limit**.
The [angular regression budgets](hydrostatic-balance.md#resolution-budget)
are 1/3, 1/6 and 1/12 on four shells with 20, 80 and 320 surface faces.
These are numerical screens. They imply neither mechanical stability
nor an upper bound on the motion after a seed. The [independent controls](motion-startproof.md)
also examine the actual response. [Reinhardt and Stadel (2017), §2, Figure 2](https://arxiv.org/pdf/1701.08296#page=4)
illustrate spurious motion from initialization for a granite particle model.
No material law or numerical threshold is transferred from that experiment.

## Scheduling

After the graph joins its node batch, the [binding](../@engine/src/initial-planet/schema/InitializationBindings.hpp)
passes a synchronous callback into the 3D solve and the last S07 force
check. Gravity processes bounded batches of independent pair evaluations
and reduces the results in S01 order. The caller joins every batch before
reading its outputs or reusing the queue. S04 source and final recovery
each use indexed output slots and report failures in point order.

## Before and after exchange

[Benjelloun, §4, equations 22–27](https://arxiv.org/pdf/2108.10148v2#page=5)
gives additive energy and entropy for immiscible constituents in local
equilibrium. The [S08 exchange](seeded-exchange.md) chooses the same
positive mass δ in kg for both legs even when the point totals differ.
If i supplies Fe and j supplies silicate, the change in U at i is
δ(u_silicate,j − u_Fe,i) J, with specific energies in J/kg. The change
at j is opposite. Proposals draw on original stocks. No energy is
generated by a density change because point mass and volume stay fixed.
Composition and specific energy can change, so recover S04 again without
the starting entropy constraint.

[Verify all mass and geometry inputs](seeded-graph.md#reusing-gravity-within-this-attempt)
before reusing the gravitational integrals. The released sample alone
enters S10 at the same clock boundary. Even at zero amplitude its
instantaneous acceleration can be nonzero. The equilibrium reconstruction
of [Grosheintz-Laval and Käppeli (2019), §2.1.2, equation 2.12](https://arxiv.org/pdf/1807.04074#page=6)
assumes a given potential and an isentropic reference. The self-field
changes with motion and S08 changes the local mixture. The simulation
applies no subtraction of the initial force.

## Reproduction and limits

Run the [80-point engine check](../@engine/test/initial-planet/CheckInitialBalance.cpp)
through `mise run test-engine`. It evaluates S10 again with the same
recovered pressures and compares each reported force pair and both
maxima. Repeat the corner check exactly at its limit and one binary64
step below it. A replacement just below the larger maximum must leave
the retained sample untouched. Perturbing the returned radial temperature
or placing the center one step above 170 GPa must fail separately.

For the [200-point control](motion-startproof.md#how-to-repeat-the-checks)
use four shells, refinement zero, zero margin, two workers, seed 42 or 43
and amplitudes 0, 0.005 and 0.01 at 3,000,000 m. Use the same input and
clock for all sites in each run. Measure the first boundary, then compare
the motion over the same ordered 10 s intervals. Check the actual point
masses and both global component sums before and after each exchange.
The [gravity comparison](seeded-checks.md#checks-on-committed-matter)
separates exact replay from the independent static quadrature.

### Reproducing the original failure

In a release CPU diagnostic call `engine::initialPlanet::initializePlanet`
with an empty store and base, two workers, 14,415,511,680,000,000 intervals,
default parameters, four shells, zero refinements, zero margin and limit
1/3. Evaluate `motion::evaluateStage` on its sample with
`motion::recoverMotionMaterial` and take the largest Euclidean norm in
`forces.accelerationMetersPerSecondSquared`. For this isolated failure
only, request one `motion::advanceMotion(matter, 2, 120.)`. This directly
tests S10 with its own substeps. It cannot stand in for twelve 10 s roots
or for the production graph.

On `d9fb4ded` the uniform-shell start had R = 6,295,578.911 m and U =
1.8086372763 × 10³¹ J. Its static residual of 0.32104 passed the limit.
The actual motion operator gave 0.72803 on point 62 and a peak corner
acceleration of 15.98891 m/s². Without exchange S04 rejected point 3 at
110.966 s, volume 625441913138200320 m³ and U = 3.0501288564 × 10²⁸ J.

To isolate the effect of column projection, compare `e7613793` with
the preceding inline S07 initializer at `e1a9bf02` using the same linked
libraries. Alternate three pairs of fresh processes. On macOS arm64,
Apple M3 Max, release, with concurrent work, the median initialization
times were 1.906 and 0.785 s for the uniform and column cases. Median peak
resident sizes from `/usr/bin/time -l` including the stage evaluation were
5,144,576 and 4,046,848 bytes. The column case completed the separate 120 s
trial in eight substeps. These measurements precede 3D equilibration.

The intermediate column-only start still accelerated. Full S04 recovery
on `a8659353` gave a relative corner residual of 0.153427 on the 200-point
grid. A test limit of 0.1 rejected corner 1 of point 5 despite a volume
maximum of 0.054343. On 3,200 points the worst corner reached 0.0900414,
above 1/12 despite a volume maximum of 0.040032. The S07 projection
therefore needs its own 3D equilibrium check on each selected mesh.

### Occupied values after 3D equilibrium

On `455d2b41`, use the same release CPU configuration and measure the
initialization call with a steady clock. The 200-point body required 42
S06 sweeps, 21 spherical S07 iterations and 12 3D iterations. A single
call on the shared machine took 5.897 s. Read the actual equivalent
radius from `planet.balance.diagnostics.equivalentRadiusMeters` and the
two energies from `result.balance`.

| Quantity | Spherical prescription | Occupied 3D state |
| --- | ---: | ---: |
| Equivalent radius (m) | 6,307,097.577 | 6,309,824.749 |
| U (J) | 1.8424920185 × 10³¹ | 1.8368193996 × 10³¹ |
| W (J) | −1.6869588371 × 10³² | −1.6794207456 × 10³² |

The maximum relative force residual was 5.1351 × 10⁻⁷ per point and
1.1404 × 10⁻⁶ at a corner (point 5, corner 1). The maximum acceleration
over all corners was 3.251913 × 10⁻⁶ m/s². Recovering S10 again with its
usual instantaneous material provider gave 3.251914 × 10⁻⁶ m/s².
The full inverse and local pressure search have distinct rounding errors.
The [80-point test](../@engine/test/initial-planet/CheckInitialBalance.cpp)
compares the two force evaluations at **identical** recovered pressures.
On this revision a separate 10 s unmixed step stopped at point 0 before
time advanced, reporting an impulse or swept volume outside the error
limit. The time-zero results establish no duration of stable evolution.

On 80 points the volume and corner maxima were 7.34430 × 10⁻⁷ and
7.91723 × 10⁻⁷. The peak acceleration was 6.97398 × 10⁻⁶ m/s². The
replacement one binary64 step below the corner maximum failed at point 1,
corner 2, preserving the previous revision.

### Exchange and scheduling on 200 points

On the same revision, zero amplitude with seed 42 reproduced S07 exactly.
Each nonzero case proposed 199 exchanges. At both 0.005 and 0.01 amplitude,
146 proposals for seed 42 and 163 for seed 43 joined points with unequal
binary64 masses. Every final point mass matched its original value exactly.
The compensated totals were 1.5229033499999995 × 10²⁴ kg Fe,
3.5534411499999986 × 10²⁴ kg Mg₂SiO₄ and 1.836819399632601 × 10³¹ J
internal energy in every case. Gravity matched the pre-exchange integrals
and a fresh integration on each published field bit for bit. The largest
absolute pressure difference between the S04 inverse and the instantaneous
motion recovery was 0.006897 Pa.

For the scheduler comparison use the [seeded reference](seeded-checks.md)
inputs `--seeded-reference 4 0 1 42 0.01` and change the worker count
to four. In a release CPU diagnostic, call
[initializePlanet](../@engine/src/seeded-planet/fn/InitializePlanet.hpp)
once with an empty store and [unrestricted batches](../@engine/test/calculation-acceptance/CompletionOrder.hpp).
Use the clock count, margin and force limit above. Alternate three pairs
of fresh processes on the same shared M3 Max. Measure only initialization
using a steady clock and `std::clock`. Measure process peak resident bytes
including output recording using `/usr/bin/time -l`.

| Workers | Elapsed range (s) | Median elapsed (s) | Median CPU (s) | Median peak (bytes) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 8.181–10.499 | 8.816 | 7.107 | 7,831,552 |
| 4 | 3.991–4.706 | 4.619 | 7.351 | 8,011,776 |

Elapsed time fell by 47.6% (1.91× speedup) for 3.4% more CPU time.
These figures include all three stages of initialization and the exchange.
The largest batch had 4,096 entries. Repeat once more with four workers
and serialized reverse completion, excluding this run from the medians.
Check the publication clock, revision and gravity binding. Compare the
layout bounds, width and capacity, S01 component offsets, keys and masses,
layer assignments, ordered corners, internal energies, momenta, S04 states,
gravity masses, potential energy and per-volume mechanical values in point
order. All seven runs matched across 84,088 bytes of scalar values without
struct padding. This checks initialization only. Subsequent motion and
archive continuation need their own checks.
