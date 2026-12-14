# A single year-zero handoff

## Input and ownership

Call [seededPlanet::initializePlanet](../@engine/src/seeded-planet/fn/InitializePlanet.hpp)
with the [S07 inputs](initial-graph.md#request-and-result) followed by
[Settings](../@simulation/src/initial-mixing-regions/schema/Settings.hpp).
A default-constructed store has neither matter nor a clock. Pass the exact
retained `store.read()` handle for a replacement. Its only roles are the
identity check and the previous revision number.

The [result](../@engine/src/seeded-planet/schema/Initialization.hpp) retains
the committed sample, the recovered material states, the original point-to-shell
map and motion gravity mechanics bound to the committed fields. Shell indices
track material lineage through 3D equilibration. The pre-exchange radial solution, pressure
forces and hydrostatic residuals describe the source alone. They stay
private to the attempt.

For replay, keep the code revision, settings (including the seed), algorithm
version, S07 parameters, shell count, surface refinements, empty index margin in
metres, maximum relative force residual and the Deep Time step count from the
clock. The [S03 store](architecture.md#cpu-sample-execution) holds only the S01
snapshot, clock and empty continuation. A time step, index rebuild, read,
render or switch to Day Time has no generator or redistribution settings.

## One attempt

1. Prepare S07 and run the [S06 pressure check](initial-planet.md#checking-pressure-coverage-before-publication)
   on the requested grid. The executor takes one lease on the retained base
   and sets the target to Deep Time step zero. No physical interval elapses.
2. On success, [the binding](../@engine/src/seeded-planet/schema/InitializationBindings.hpp)
   uses the same [equilibrium](initial-equilibrium.md) as direct S07.
   The final occupied geometry, kilograms and joules enter S01. At zero margin
   derive the spatial layout from the same ordered extents as motion and restoration.
   S01 assembles private source columns with revision zero. These have no
   public handle or spatial index. Independently recover every S04 state,
   verify the [projection and force balance](motion-start.md) and check S07 totals.
3. [Redistribute](../@engine/src/seeded-planet/fn/Redistribute.hpp) reads source
   [inventories](seeded-matter.md) including the component energies selected
   by S04. [Region proposals](seeded-region.md) and the [joint exchange](seeded-exchange.md)
   share that immutable source. Only after settlement can the private point
   components and internal joules change. The two sources of an exchange
   can have different total masses. Both sides exchange the same kilograms.
   Each departing component carries its own source energy per kilogram.
   Zero amplitude retains the original inputs, including their component keys.
   A nonzero amplitude with no representable Fe redistribution fails.
4. S03 calls `commitMatter` once for the final points. It checks the S01 index,
   including overlap and coverage, on the unchanged geometry. The candidate
   has revision 1 on first creation or the preceding revision plus one.
   Independently verify component and energy totals, every point's mass,
   density, momentum and four corners. Recover the final S04 states and
   check S05 against the same immutable fields that would be published.
   The final pressures may depart from hydrostatic balance. No radial
   temperature, pressure or phase target enters this inversion.
5. The ordinary S03 publication exchanges the sample under the store lock.
   A failed projection, worker exception, invalid final state, exhausted
   revision or superseded lease cannot publish any part of the attempt.
   A concurrent replacement keeps its own handle even when its revision
   number matches the discarded base. The returned sample is the handle
   from the exchange, preserving its association with the derived columns
   even if another publication follows immediately.

## Work ordering

[Recovery](../@engine/src/initial-planet/fn/RecoverMaterial.hpp) issues two
synchronous batches through the caller's [work queue](architecture.md#work-queue),
one before and one after exchange. Each task reads just one S01 point's
component kilograms, occupied cubic metres and internal joules. It runs the
[S04 inverse](mixture.md) with the two production laws. Indexed result and
error slots keep the first failing point in S01 order independent of scheduling.
Every occupied volume next to vacuum participates. The shell index supplies
context for a diagnostic only.

Each 3D equilibrium trial and the final pre-exchange force check also
use the caller's queue for [gravity](motion-gravity.md). Pair evaluations
write separate outputs. The reduction reads them in canonical point order
after the queue joins the batch. The graph does not issue nested calls.
Gravity batches can contain more items than an S04 batch.

A reversed scheduler can call `evaluate(count - 1 - index)` from its
`runBatch(count, evaluate)` adapter over the same queue. Other work retains
its ordinary ordering. Neither worker count nor task order enters the
selection of regions or the exchange sums.

## Reusing gravity within this attempt

[The motion gravity integrator](../@simulation/src/motion-gravity/fn/EvaluateMotionGravity.cpp)
uses each tetrahedron and its total mass in S01 order, including for self
interactions. See [the gravity quadrature](motion-gravity.md).
[Point queries](../@simulation/src/gravity/fn/GravityAt.cpp) use those inputs
and the requested position. Changing the component partition at fixed total
mass changes no S05 input. This relies on uniform mass density inside each
S01 point. A future subvolume mass distribution would require a new check.

The private binding obtains the gravity integrals during the S07 force check.
It checks that the original field retains the exact projected S01 columns
and that every source volume has a result. There is no input for caller-supplied
forces or energies. Assemble a fresh gravity field from the final S01 columns.
[Compare the fields](../@engine/src/seeded-planet/fn/VerifyGravity.hpp) with
zero tolerance. Require the same positive point count, mass count and volume
count. For each point compare all twelve ordered vertex coordinates in metres
and the total kilograms, bit for bit in binary64, including signed zeros.
A shared revision number provides no evidence of identity.

Only then can the binding move the entire vector of centroids, mean
accelerations, forces, torques and self energies to the result, with the
original total gravitational energy and the new field. Reuse lasts for
this handoff alone. Any failed comparison rejects the attempt.
The [game](../@engine/src/planet-run/fn/PlanetModel.cpp) evaluates the
post-exchange S10 state at zero duration, including pressure and gravity,
before exposing its first snapshot.

[Negative controls](../@engine/test/seeded-gravity/CheckGravitySources.hpp)
keep the same revision and vary mass, a single vertex coordinate, the sign
of zero, point count or order. Distinct compositions at the same mass and
geometry pass the gravity comparison. Component and energy conservation
are checked separately. The [engine checks](seeded-checks.md) recompute motion
gravity on the published fields for exact replay. The static S05 quadrature
provides a separate numerical comparison.

```sh
mise run test-engine
.out/engine/derivean-engine-tests --seeded-gravity 4 1 4 42
.out/engine/derivean-engine-tests --seeded-gravity 4 2 4 42
```

See [the current controls](motion-start.md) for the 3D equilibrium.
The following gravity figures and cost comparison cover the uniform-shell
projection at `da946936`. With the default scenario, seed 42, amplitude 0.01
and length 3,000,000 m, the fresh calculation matched all binary64 masses, mechanical outputs
and energies on each grid separately. Both gravity fields retained the
published S01 columns. The total potential energies were
−1.6790443382366533 × 10³² J for 800 points and
−1.6795615251863117 × 10³² J for 3,200 points.

## Historical cost of gravity reuse

The figures here describe the preceding uniform-shell geometry only.
On macOS arm64, Apple M3 Max, compare release builds at `0faef89a`
(two complete integrations) and `da946936` (one integration and verified
reuse). Use an empty store and a four-thread queue including the caller.
Request the default S07 parameters, four shells, zero empty margin, three
Deep Time steps in the clock and `Settings{42}`. Surface refinement 1 uses
a relative force limit of 1/6 and refinement 2 uses 1/12. Each call produces
revision 1 at step zero.

Measure the synchronous initialization call with a steady clock and process
CPU time. Time each `gravityMechanicsWithDiagnostics` call separately.
The S05 columns below are wall seconds within the total. Peak resident
memory covers one process per call, measured with `/usr/bin/time -l`.
Alternate the two builds, original first. Report the median of each
column from three pairs for 800 points and a single pair for 3,200 points.
The independent check above runs separately.

| Points | Build | Wall (s) | CPU (s) | S05 source (s) | S05 second integration (s) | Peak (bytes) |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 800 | `0faef89a` | 6.343 | 7.088 | 3.015 | 3.048 | 8,192,000 |
| 800 | `da946936` | 3.419 | 4.182 | 3.081 | — | 7,798,784 |
| 3,200 | `0faef89a` | 44.577 | 47.384 | 22.998 | 20.516 | 19,431,424 |
| 3,200 | `da946936` | 21.608 | 24.311 | 20.618 | — | 18,513,920 |

The new S05 field assembly and binary64 comparison took approximately
10 and 3.6 µs respectively for 800 points, 31 and 11 µs for 3,200.
These short timings include instrumentation overhead. The first integration
also varies with system load. Only the second integration was removed.
The remaining S05 integration dominates these workloads.

## Failure inside the final inversion

At `da946936`, with the default scenario, three shells, zero refinements,
zero empty margin, force limit 1/3 and `Settings{2, 1., 2'000'000.}`, S07 succeeds.
Point 6 in shell 0 then has 1.4282086981986065 × 10²¹ kg
Fe and 7.9724292647643502 × 10²¹ kg Mg₂SiO₄ in 1.5601422100334523 × 10¹⁸ m³,
with 6.1929706197196614 × 10²⁸ J. S04 reports no occupied solution in
its common pressure range of 10.4 Pa to 170 GPa. The store retained the
preceding handle, including its revision and clock. This is a rejection
control at full amplitude. It supplies no calibration of the mixing scale.
