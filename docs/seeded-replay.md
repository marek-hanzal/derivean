# Continuing a seeded planet

## What crosses the boundary

The [initialization result](../@engine/src/seeded-planet/schema/Initialization.hpp)
retains the scenario, resolution, settings and algorithm version for reproduction.
Only its committed sample enters [S03](architecture.md#cpu-sample-execution).
That sample consists of an immutable S01 matter view, the exact sample clock
and an empty law continuation. Keep the original result with its original
handle. A later revision needs fresh material and gravity readings.

Run `mise run test-engine` from the repository root.
[The control](../@engine/test/seeded-replay/Continuation.cpp) requests the
[default S07 mixture](initial-planet.md) with seed 42, default mixing settings,
two shells, no angular refinement, zero empty margin, [force limit 1/3](hydrostatic-balance.md#resolution-budget)
and two worker threads including the caller. This is the smallest S07 grid,
with 80 occupied tetrahedra. At least one local iron fraction must differ
from the prescribed fraction by more than [the S07 homogeneous rounding
allowance](initial-graph.md#checks-and-commands) of eight binary64 epsilons.

The test makes a copy of the confirmed result and changes only
`settings.seed` to 43. The two stores start from the same immutable
inventory at revision 1 and the same zero clock. The
[continuation](../@engine/test/seeded-replay/Evolution.cpp) takes only
the two stores and a queue. Its translation unit has no initialization
or generator input.

## Two positive transfers per run

The test graph uses the [two S04 component laws and point settlement](thermodynamic-graph.md).
At the end of each interval, point 0 supplies point 1 with 2⁸⁰ J
(1.2089258196146292 × 10²⁴ J). This imposed pulse exercises the accounting
and makes no prediction about natural heat flow or mechanical motion.
The power of two is large relative to the energy spacing at both points,
so the test requires the exact signed change on each side with zero
tolerance. All other energies, component identities and masses, tetrahedron
corners and momenta must stay fixed.

| Boundary | Revision | Time |
| --- | ---: | --- |
| Initialization | 1 | Deep Time, step 0 of 1 |
| First transfer | 2 | Deep Time, step 1 of 1 |
| Enter play | 2 | Same instant and matter handle in Day Time |
| Second transfer | 3 | Day Time, exactly 1/128 s later |

Each store prepares its own [clock transitions](intervals.md). After the
balance node and before final equilibrium recovery, a work-budget pause
must leave the prior sample visible. A successful step publishes exactly once.
At the mode change the test rebuilds the index and reads the recipient at
its centroid from the same fields.

Compare all S01 columns, revision, index entries, continuation and exact
clock at each boundary. After each transfer, recover all S04 states from the
published fields and compare every scalar and both phase partitions,
including specific internal energy per component. At the final boundary
independently evaluate [gravity on the moving supports](motion-gravity.md)
for both inventories. Compare masses, centroids, accelerations, volume
and corner forces, torques, self energies and total gravitational energy.
All replay comparisons require exact equality on the same build.

## Checking generator calls

[Region selection](../@simulation/src/initial-mixing-regions/fn/Regions.cpp)
contains the sole call to `philox`. On macOS arm64, after building the engine
tests, run the [separate call check](../@engine/test/seeded-replay/check_generator.sh).

```sh
sh @engine/test/seeded-replay/check_generator.sh
/usr/bin/time -lp .out/engine/seeded-replay
```

The check links the xmake release objects with symbols retained. LLDB counts
calls across all threads and writes the cumulative totals to
`.out/engine/seeded-replay.log`. After `compareEvolution` returns, the script
sets a breakpoint on `initialEquilibrium::solve` and skips its first hit
during the replacement. The next hit marks the start of the serial control.

| Checkpoint | `chooseCenters` | `enterDayTime` |
| --- | ---: | ---: |
| 1. Entry to `compareEvolution` after initial publication | 1 | 0 |
| 2. Return from `compareEvolution` | 1 | 2 |
| 3. Entry to the serial solve after the failed replacement | 2 | 2 |
| 4. Process exit after the serial reconstruction | 3 | 2 |

Initial publication accounts for the first region selection. Compare the
increments between consecutive checkpoints.

- **1 to 2.** Both stores enter Day Time once. Neither continuation selects
  regions, including during index rebuilds, position queries and transfers.
- **2 to 3.** The rejected replacement selects regions once. Neither store
  enters Day Time again.
- **3 to 4.** The serial reconstruction independently selects regions once
  for the same exchange. The Day Time count stays fixed and the process
  must exit successfully.

The two selections on either side of checkpoint 3 confirm that the
breakpoint detects generation in both rejection paths on macOS arm64.
The ordinary C++ control runs without a debugger. Injecting a discarded
call to `chooseCenters` between the two mode switches doubled its count
from one to two by checkpoint 2. The call check failed even though both
physical histories still matched.

## Rejected replacement

A new initialization with amplitude 1 and length 3,000,000 m reaches S04
after the exchange. S04 reports `No occupied solution` within the supported
pressure interval of 10.4 Pa to 170 GPa. The control checks the stage, shell,
point, component masses, volume, internal energy and pressure units in the
diagnostic. The earlier Day Time handle, exact time, revision 3 and all
copied matter columns must survive unchanged. Before, during and after each
queue batch a reader must still get the prior handle. This covers both S04
passes over the source and redistributed points, including the first
initialization when the visible handle is empty.

With seed 8 and three shells, the [serial control](seeded-checks.md#rejected-exchange)
locates the first rejected point in ascending order. On `b3591be5` this was
point 4 of shell 0. The whole replay including the serial reconstruction
took 10.81 s outside LLDB on the shared macOS arm64 host. Peak resident
memory was 8,552,448 bytes.

The following historical measurements used production revision `0faef89a` on macOS
arm64 with two threads. The table gives wall time for the replacement
request alone. The angular refinement sets the force limit to 1/3 or 1/6.
The current control retains the inputs of the first row. The rejected
point can change with the initial geometry. The other rows are cost checks.
For those runs, supply the listed shell count, angular refinement, force limit
and seed to the replacement call while keeping the same starting sample.
Across three runs outside the debugger the full control took 1.93–1.95 s
with a maximum resident set of 5,685,248 bytes.

| Seed | Shells | Refinement | First rejected shell and point | Seconds |
| ---: | ---: | ---: | --- | ---: |
| 8 | 3 | 0 | 0, 2 | 0.512 |
| 8 | 4 | 1 | 0, 0 | 3.506 |
| 43 | 8 | 1 | 2, 549 | 14.135 |

For the first row the rejected point contained 1.4112428783799787 × 10²¹ kg
of iron and 7.9893950845829775 × 10²¹ kg of silicate in
1.5601422100334523 × 10¹⁸ m³ at 6.1950180828398185 × 10²⁸ J. The control
uses the three-shell grid to exercise a real material rejection at low cost.
The same amplitude alone does not guarantee rejection on a coarser grid.
