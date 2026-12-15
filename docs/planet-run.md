# Running one planet

[PlanetRun](../@engine/src/planet-run/service/PlanetRun.hpp) owns one background
coordinator and a [work queue](architecture.md#work-queue) of four participants
including that coordinator. Window and [MCP](planet-control.md) commands share
this service. A successful command means that the service accepted the request.
Read the resulting status to find out which boundary it has reached.

## Commands and observations

- `start` checks the [configuration](../@engine/src/planet-run/fn/CheckConfiguration.hpp)
  before replacing any state. Seed zero is valid. Seed, step count and target
  retain all 64 bits. Four shells and surface refinements 0, 1 and 2 give the
  desktop presets of 200, 800 and 3,200 initial occupied volumes. The temporal
  division and the current number of material owners are separate. A positive
  step count and a target from zero through that count are required.
  The S08 mixing amplitude in [0, 1] belongs to the initial configuration.
  The default division of 14,415,511,680,000,000 gives exactly 10 s per
  Deep Time step. A request for five steps asks for five successive commits.
  The division, destination and internal substep count are independent.
  See the [3D equilibrium measurements](motion-startproof.md#spatial-relaxation-at-fixed-composition-and-entropy)
  for initialization on 200 and 800 owners and the [first step](motion-reference.md#first-step-and-numerical-resolution)
  for duration limits. The [six samples at `980a9e2e`](motion-run.md#historical-projection-before-3d-relaxation)
  predate 3D relaxation.
- Each start gets a new identity within the controller. An empty or initializing
  run has no measurements. Keep the immutable snapshot returned by one `read()`
  for a whole frame or query. Use its sample for revision, step, mode and exact
  elapsed seconds. The configuration records the original request. The separate
  status field `targetStep` tracks the current destination.
- `advance(m)` caps a positive jump at the end of Deep Time using
  [S03](intervals.md#deep-time-and-day-time). `runTo(k)` chooses a strictly
  later boundary within the run. Neither can replace an active request. After
  pausing, a new destination replaces the previous target. Use [ageYears](../@engine/src/planet-run/fn/AgeYears.hpp)
  to preview a boundary or convert an observed clock to exact Julian years.
  Both preview arguments and both commands accept [integer inputs](../@engine/src/planet-run/schema/StepInput.hpp)
  with the original sign and magnitude. The public C++ signatures exclude
  floating-point and Boolean arguments. Only a checked destination becomes
  an unsigned step index. A nonpositive relative request leaves the run intact.
- `pause()` between steps stops immediately. During initialization or an accepted
  step, `pauseRequested` allows that operation to finish. A successful commit
  then becomes `paused`, with its destination intact. Reaching the destination
  also pauses the run. A failed operation retains its last complete snapshot,
  request and diagnostic. Failed initialization has no snapshot. `resume()`
  retries from that boundary or retries initialization after the cause is removed.
- At any paused Deep Time step `0 ≤ k ≤ N`, `enterDayTime()` preserves the matter
  handle, continuation, revision, indices and exact instant, changing only the clock
  mode and clearing any remaining Deep Time jump target. From any paused Day Time
  state, `returnToDeepTime()` switches back to Deep Time at the exact current clock,
  advancing `step` across any Deep Time grid boundaries crossed during Day Time.
  `advanceDayTime` accepts one positive exact duration per request. Mode transitions
  and Day Time advances are asynchronous. A mode change alone cannot be identified
  from a matter revision number. Following a failed Day Time step, a new positive
  duration replaces the failed request at the retained boundary, or
  `returnToDeepTime()` exits cleanly. `resume()` retries its original duration if no
  replacement was requested.

## Publication and cancellation

[The worker](../@engine/src/planet-run/service/RunController.hpp) releases the
status lock before computation. It runs [S08](seeded-graph.md) in an empty
store with the S07 defaults, zero empty margin, the selected seed and amplitude,
and the
[S06 force budget](hydrostatic-balance.md) of 1/3 divided by two for each
surface refinement. The first publication has revision 1 and step zero.
A later target needs no acknowledgment from the display. Each snapshot
retains the S08 algorithm version returned by initialization. The version
identifies the mixing algorithm and stays fixed as matter revisions advance.

At the initial boundary the worker evaluates the forces using the
[same motion law](motion-run.md) used for a moving planet. This binds the
endpoint pressure and gravity accelerations to the original S08 inventory.
After the last S08 batch has joined, S05 borrows the same queue for
[bounded batches of pairs](../@simulation/src/motion-gravity/fn/EvaluateMotionGravity.cpp).
The caller reduces the results in source order. The callback expires on
return. A stage inside a scheduled S03 node uses the serial pair loop to
avoid submitting work to an already active queue. At zero elapsed duration
there is no interval work.

For each following boundary the worker prepares one exact S03 transition.
[PlanetModel](../@engine/src/planet-run/fn/PlanetModel.cpp) seeds a private
S03 store with the previous sample. Both time modes use the same
[production graph](../@engine/src/planet-run/fn/PlanetGraph.hpp).
[Spatial accuracy](../@simulation/src/motion-accuracy/fn/MotionAccuracy.cpp)
depends on the motion at material contacts. S09e checks each requested
partition and rebuilds the index. The settlement node requires an empty
selection before the motion node can run. S03 handles any earlier S09e
time cut first. Only the node responsible for the cut charges it to its
budget. The [motion node](motion-run.md) requests
shorter intervals as needed. S03 keeps every intermediate result private
until the entire physical interval and its balances pass. A request outside
the numerical or material limits fails at its last published boundary.

[The S04 column](../@engine/src/planet-run/service/MaterialColumn.cpp) owns
a shared immutable vector and the exact S01 fields it describes.
[Source verification](../@simulation/src/spatial-thermal/fn/MaterialStateSource.cpp)
compares occupied volume, density, internal energy, ordered components and phase
masses against those fields and rejects a nonfinite component energy in
joules. Momentum may vary across a material volume.
The single recovered thermal state requires uniform component and internal
energy densities. A copied column from another inventory is rejected before the
next attempt, even at the same seed and revision. A fresh gravity field must
match every ordered mass and vertex bit for bit before retaining the accepted
endpoint mechanics on the successor revision.

[Snapshot](../@engine/src/planet-run/schema/Snapshot.hpp) binds its motion
report and S01 fields at publication. Two weak references check both object
identities on a copy without retaining an older state. A clock-only transition
keeps the instantaneous acceleration and establishes a new binding without
carrying work across the boundary.

[Motion readers](../@engine/src/planet-diagnostics/fn/ReadPlanetMotion.cpp)
check work and acceleration for finiteness as they read the requested owners.
The interval balance reader checks the reported energy residual against the
[work allowance](motion-balance.md). For unchanged supports it also checks
linear and angular momentum against the independent signed endpoint sums
when available. A remap changes the opening supports of the drift. Its
momentum comparison needs the [separate replay check](motion-replay.md).
A rejected reading marks only the affected measurement unavailable.

[The surface reference](surface-height.md) is measured once for each new
inventory. The sample, S04 states, S05 mechanics, motion report, original shell
mapping and reference become visible together. [Publication](../@engine/src/planet-run/fn/ComputeBoundary.hpp)
requires the expected run identity, successor revision and exact clock.
Failure discards the private candidate. Under the status lock the worker
checks that the request still belongs to the active run. Readers can retain
older handles, while the service keeps no history. Exhausting the unsigned
64-bit revision space rejects the next sample without wrapping. Revision 1
belongs to initialization, so the clock can describe one more Deep Time
step than can be committed in a single run at the largest possible division.

Restart and destruction request cooperative cancellation outside the lock.
The worker checks cancellation before each scheduled calculation and material
task and during the gravity integration. Work already inside a task or interaction
can finish. Cancellation leaves the physical arithmetic unchanged. A late
result or error from a superseded run is discarded even if work finished
before noticing cancellation. Destruction wakes and joins the coordinator
before releasing the queue and model. See the [C++ thread and mutex contract](credits.md#sample-execution-and-transfers).

## Failed motion trials

[TrialMotion](../@simulation/src/planet-motion-step/fn/TrialMotion.cpp) may
request a shorter duration only for an [explicit reason](../@simulation/src/planet-motion/fn/CanShorten.hpp).
A physical cut supplies a duration. An unsupported S04 trial or a numerical
limit on the drift can request a half step. Storage failures, cancellation
and unclassified errors terminate the attempt. The original boundary
remains published. A technical failure on the last retry also takes
precedence over a preceding unsupported material state.

Run the [motionBalance controls](../@simulation/test/motion-balance/MotionDomainTests.cpp)
with `mise run test-core --only motionBalance`. On a 0.25 s trial, the same
failure text at 0.125 or 0.25 s leads to a 0.125 s cut only when the material
provider reports a domain limit. A translating 4 kg owner also checks a
terminal failure after 24 cuts at the same starting boundary.

For the macOS arm64 release CPU check, restore revision 1 of seed 42,
200 owners, amplitude 0.01 and 10 s roots. Use one participant and inject
one `std::bad_alloc` during the first advance. Select the first matching
allocation by function on the stack and byte size in each independent run.
For functions also run on the opening state, select the second match.

| Function | Bytes | Match |
| --- | ---: | ---: |
| `makeMatterView` | 9,600 | 1 |
| `storeMotion` | 35,200 | 1 |
| `evaluateMotionGravity` | 20,800 | 2 |
| `firstMotionContacts` | 9,600 | 1 |
| `motionVelocities` | 19,200 | 2 |
| `recoverMotionMaterial` | 16,000 | 2 |

At `43315978` the first five faults produced two accepted steps and
2.6561267640014332 × 10²⁸ J at owner zero. The clean step took one interval
and gave 2.6561268011218838 × 10²⁸ J. At `56b6d70f` all six faults rejected
the advance and re-encoding the source reproduced every byte of the opening
v2 archive. Retrying without a fault reproduced the clean closing archive.
The allocation sizes depend on the build and platform.

## Initial force evaluation

The [step-zero check](../@engine/test/planet-run/CheckInitialMaterial.cpp)
compares both S04 inversions against the same volume, energy and density
exactly. Each pressure and temperature must reproduce the published phases.
Allow four binary64 epsilons for reconstructing the liquid fraction,
interpolation and rounding back to stock units. Summing phases uses the
[S08 inventory budgets](seeded-checks.md). Gravity comes directly from S08.
Replaying S10 still requires identical motion and material columns.

On the S07/S08 inventory at `7b912916`, use a release CPU build on macOS
arm64, seed 42, four shells, 200 volumes, amplitude 0.01 and 10 s roots.
Retain the same initial S08 matter for all four calls to
[evaluateStage](../@simulation/src/planet-motion-stage/fn/EvaluateStage.cpp).
Use the production material provider and alternate serial, two participants,
two participants and serial. Time the entire instantaneous stage, excluding
S08. The shared host gave 0.826, 0.416, 0.518 and 0.863 s wall time and
0.373, 0.393, 0.361 and 0.365 s process CPU time, respectively.

Each parallel call scheduled 19,900 pairs in five batches. Compare the
[S05 scalar and vector representations](../@simulation/test/motion-gravity/SameGravity.hpp)
including every corner force against the first call. All bits matched.
Requesting cancellation after the first batch returned a failed stage.
With the two-participant worker, reloading the initial v2 inventory and
recomputing its serial stage preserved the published mechanics and
accelerations. These measurements cover the initial stage only.

## CPU observations before partitioning

These historical service measurements predate movement. The [first
motion measurements](motion-run.md#measurements) on the S07/S08 inventory
from `c6c27ce5` include physical substeps. The eight-division run below
exceeds the mechanical work budget for that inventory.

Single release runs on Apple M3 Max, macOS arm64, at `2caf1d3c`. Compare the
[synchronous S08 control](seeded-checks.md) with the service on the same
seed and grid in each row. The control uses one clock division and times
initialization alone. The service uses eight divisions. Its target time
includes initialization and any requested steps. Peak resident bytes from
`/usr/bin/time -l` cover the entire respective process, including retained
samples and checks. The processes have different drivers. These measurements
exclude the display and vary with concurrent load.

| Points | Seed | S08 seconds | S08 peak bytes | Target | Seconds to target | Service peak bytes | Remaining steps to 8, ms |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 0 | 0.801 | 5,685,248 | 0 | 0.826 | 5,816,320 | 8.87 |
| 800 | 42 | 3.235 | 8,667,136 | 0 | 3.313 | 9,945,088 | 29.55 |
| 3,200 | 43 | 22.436 | 19,103,744 | 2 | 22.191 | 21,118,976 | 100.20 |

For the service, time `start` through the first paused observation with a
steady clock, sleeping 100 microseconds between reads. Then advance one
step at a time through 7 and request +5. Compare every S01 column against
the retained target and the gravitational energy against the S08 control.
On the first two grids, enter Day Time separately and request 128 successive
intervals of 1/128 s. Each run gained exactly one second in 134 and 459 ms
respectively. The largest observed start call took 0.062 ms. The longest
read during these runs took 0.012 ms rounded up. These are observations,
without a scheduling guarantee.

With seed 42, refinement 2 and target zero, destroying the service three
seconds after start took 0.262 ms. In a separate restart check replace that
grid after two seconds with seed zero, refinement zero, maximum step count
and maximum target. Request pause during initialization. The start call
took 0.004 ms and the replacement reached step zero in 818 ms. After resuming
and observing step 5, a pause completed at 6 in 0.906 ms. A new target of 8
then completed in the same run. See [command and site checks](planet-checks.md)
for repeatable graph, rejection, replacement and clock controls.

At `1a72116d`, all three service runs above retained the same S04 storage,
the correct S01 association for each snapshot and the S08 algorithm version
through every observed step. The respective times to target
were 0.847, 3.248 and 29.778 s, with 9.33, 28.66 and 101.58 ms for the
remaining steps to 8. Peak resident sizes were 5,570,560, 9,420,800 and
20,496,384 bytes. Single runs under varying load cannot isolate the cost of
the new check. The 800-point Day Time sequence took 435 ms. Swapping the
entire material column between seeds 42 and 43 at step 2/8, refinement 0,
previously published 200 inconsistent energies on the next step. The model
now rejects that input, as well as a column from a separate seed-42 run.
